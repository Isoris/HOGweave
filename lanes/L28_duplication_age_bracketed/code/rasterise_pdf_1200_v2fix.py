"""Figure-fix lane 2026-12-02: 1200-dpi PNG from an existing vector PDF (no redraw, no data touched).
Reads JOBS_v2fix_2026-12-02.tsv beside this script (figure, pdf, pdf_md5_recorded, old_png, old_dpi; paths relative to
this folder). For each row: check the PDF md5, rasterise page 1 with MuPDF at 1200 dpi in bands (RAM = one band; free RAM
>= 0.8 GB checked before every band), stream the bands into <pdf stem>_v2fix_2026-12-02.png beside the source PDF.
usage: python rasterise_pdf_1200_v2fix.py [row number ...]"""
import csv, hashlib, math, os, struct, sys, zlib
import numpy as np
import pymupdf
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
from banded_png import wait_ram, _chunk
TAG = 'v2fix_2026-12-02'; DPI = 1200; BAND = 800


def md5(p):
    h = hashlib.md5()
    with open(p, 'rb') as f:
        for b in iter(lambda: f.read(1 << 20), b''): h.update(b)
    return h.hexdigest()


def jobs():
    rows = list(csv.DictReader(open(os.path.join(HERE, f'JOBS_{TAG}.tsv'), encoding='utf-8'), delimiter='\t'))
    for r in rows:
        r['pdf'] = os.path.normpath(os.path.join(HERE, r['pdf'])); r['old_png'] = os.path.normpath(os.path.join(HERE, r['old_png']))
        st = os.path.splitext(r['pdf'])[0]; r['out'] = st + ('' if st.endswith(TAG) else f'_{TAG}') + '.png'
    return rows


def band(page, y0, y1, W, dpi=DPI, pad=32):
    """RGB array of pixel rows y0..y1 (page rendered at dpi, white background). The clip is rendered with `pad` extra rows above and
    below, which are cut off: MuPDF anti-aliases shapes that cross a clip edge slightly differently in the edge row (first run, pad 0:
    up to 20 grey levels on a few hundred pixels per band edge), so no kept row may be a clip-edge row."""
    s = 72 / dpi; Hp = int(math.ceil(page.rect.height * dpi / 72 - 1e-3)); a0, a1 = max(0, y0 - pad), min(Hp, y1 + pad)
    pm = page.get_pixmap(matrix=pymupdf.Matrix(dpi / 72, dpi / 72), clip=pymupdf.Rect(0, a0 * s, W * s, a1 * s), alpha=False,
                         colorspace=pymupdf.csRGB)
    a = np.frombuffer(pm.samples, np.uint8).reshape(pm.height, pm.stride)[:, :pm.width * 3].reshape(pm.height, pm.width, 3)
    if (pm.width, pm.height) != (W, a1 - a0):
        raise ValueError(f'band {y0}-{y1}: got {pm.width} x {pm.height}, wanted {W} x {a1 - a0}')
    return a[y0 - a0:y0 - a0 + (y1 - y0)]


def size_px(page, dpi=DPI):
    return int(math.ceil(page.rect.width * dpi / 72 - 1e-3)), int(math.ceil(page.rect.height * dpi / 72 - 1e-3))


def run(r):
    if md5(r['pdf']) != r['pdf_md5_recorded']:
        raise SystemExit(f"{{data version}} {r['pdf']}: md5 {md5(r['pdf'])} is not the recorded {r['pdf_md5_recorded']}: not rendered")
    doc = pymupdf.open(r['pdf']); page = doc[0]; W, H = size_px(page)
    comp = zlib.compressobj(6)
    with open(r['out'], 'wb') as fh:
        fh.write(b'\x89PNG\r\n\x1a\n')
        _chunk(fh, b'IHDR', struct.pack('>IIBBBBB', W, H, 8, 2, 0, 0, 0))
        ppm = int(round(DPI / 0.0254)); _chunk(fh, b'pHYs', struct.pack('>IIB', ppm, ppm, 1))
        for y0 in range(0, H, BAND):
            y1 = min(H, y0 + BAND); wait_ram(0.8)
            a = band(page, y0, y1, W)
            rows = np.zeros((y1 - y0, 1 + W * 3), np.uint8); rows[:, 1:] = a.reshape(y1 - y0, W * 3)
            d = comp.compress(rows.tobytes())
            if d: _chunk(fh, b'IDAT', d)
        d = comp.flush()
        if d: _chunk(fh, b'IDAT', d)
        _chunk(fh, b'IEND', b'')
    print(r['out'], W, H, DPI, md5(r['out']), flush=True)


if __name__ == '__main__':
    sel = set(sys.argv[1:])
    for i, r in enumerate(jobs(), 1):
        if not sel or str(i) in sel: run(r)
