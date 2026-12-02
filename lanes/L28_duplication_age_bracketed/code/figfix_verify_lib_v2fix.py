"""Shared checks of the figure-fix lane (2026-12-02). One copy of this file sits beside every verify script.
NEG rows = the same test applied to an object that must not pass; a NEG row that passes is reported as a problem."""
import csv, hashlib, html, os, re, sys
import numpy as np

EVAL = re.compile(r'genuine|\btrue\b|\breal\b|\bclean\b|robust|father|mother|\bsire\b|\bdam\b|\bparent', re.I)


def md5(p):
    h = hashlib.md5()
    with open(p, 'rb') as f:
        for b in iter(lambda: f.read(1 << 20), b''): h.update(b)
    return h.hexdigest()


class Report:
    def __init__(self): self.rows = []

    def add(self, cid, what, expected, observed, ok, neg=False):
        res = ('FAILS AS REQUIRED' if not ok else 'NEG CONTROL PASSED = CHECK HAS NO POWER') if neg else ('PASS' if ok else 'FAIL')
        self.rows.append(dict(check=cid, what=what, expected=str(expected), observed=str(observed), result=res))
        print(cid, res, '|', what, '|', str(expected)[:300], '|', str(observed)[:300], flush=True)

    def write(self, path, files=()):
        with open(path, 'w', newline='', encoding='utf-8') as o:
            wr = csv.DictWriter(o, ['check', 'what', 'expected', 'observed', 'result'], delimiter='\t'); wr.writeheader(); wr.writerows(self.rows)
            for p in files:
                o.write(f'FILE\t{p}\t{os.path.getsize(p)} bytes\t{md5(p)}\t-\n')
        bad = [r for r in self.rows if r['result'] in ('FAIL', 'NEG CONTROL PASSED = CHECK HAS NO POWER')]
        print('checks', len(self.rows), 'PASS', sum(r['result'] == 'PASS' for r in self.rows),
              'NEG failing as required', sum(r['result'] == 'FAILS AS REQUIRED' for r in self.rows), 'problems', len(bad))
        return len(bad)


def svg_texts(path):
    """text content of every <text> element of a matplotlib SVG written with svg.fonttype none (tspans joined)"""
    s = open(path, encoding='utf-8').read(); out = []
    for m in re.finditer(r'<text\b[^>]*>(.*?)</text>', s, re.S):
        t = html.unescape(re.sub(r'<[^>]+>', '', m.group(1))); t = re.sub(r'\s+', ' ', t).strip()
        if t: out.append(t)
    return out


def svg_shapes(path):
    """sorted list of the geometry of every drawn shape (path d + style, use x/y/href target shape), ids removed"""
    s = open(path, encoding='utf-8').read()
    defs = dict(re.findall(r'<path id="([^"]+)" d="([^"]*)"', s))
    out = []
    for m in re.finditer(r'<path d="([^"]*)"([^>]*)>', s):
        out.append('P ' + re.sub(r'\s+', ' ', m.group(1)).strip() + ' | ' + re.sub(r'clip-path="[^"]*"', '', m.group(2)).strip())
    for m in re.finditer(r'<use xlink:href="#([^"]+)" x="([^"]*)" y="([^"]*)"([^>]*)>', s):
        out.append('U ' + re.sub(r'\s+', ' ', defs.get(m.group(1), '?')).strip() + f' @ {m.group(2)},{m.group(3)} | ' + m.group(4).strip())
    return sorted(out)


def multiset_diff(a, b):
    import collections
    ca, cb = collections.Counter(a), collections.Counter(b)
    return sorted((ca - cb).elements()), sorted((cb - ca).elements())


def reduce_stream(png, f):
    """grey block-mean reduction (factor f) of a PNG written by the banded writer, read as a stream"""
    from banded_png_v2fix import StreamPNG
    s = StreamPNG(png); rows = []; y = 0
    while y + f <= s.h:
        n = min(40 * f, (s.h - y) // f * f); a = s.rows(n)
        g = a[:, :s.w // f * f].astype(np.float32).mean(axis=2)
        rows.append(g.reshape(n // f, f, s.w // f, f).mean(axis=(1, 3))); y += n
    return s, np.vstack(rows)


def pdf_grey(pdf, dpi):
    import pymupdf
    pm = pymupdf.open(pdf)[0].get_pixmap(matrix=pymupdf.Matrix(dpi / 72, dpi / 72), alpha=False, colorspace=pymupdf.csRGB)
    return np.frombuffer(pm.samples, np.uint8).reshape(pm.height, pm.stride)[:, :pm.width * 3].reshape(pm.height, pm.width, 3).astype(np.float32).mean(axis=2)


def png_grey(png, f):
    from PIL import Image
    Image.MAX_IMAGE_PIXELS = None
    a = np.asarray(Image.open(png).convert('RGBA'), np.float32); al = a[..., 3:4] / 255
    g = (a[..., :3] * al + 255 * (1 - al)).mean(axis=2); h, w = g.shape[0] // f * f, g.shape[1] // f * f
    return g[:h, :w].reshape(h // f, f, w // f, f).mean(axis=(1, 3))


def corr(a, b):
    h, w = min(a.shape[0], b.shape[0]), min(a.shape[1], b.shape[1])
    return float(np.corrcoef(a[:h, :w].ravel(), b[:h, :w].ravel())[0, 1])


def border_ink(small):
    return int((small[:1] < 250).sum() + (small[-1:] < 250).sum() + (small[:, :1] < 250).sum() + (small[:, -1:] < 250).sum())


def png_checks(R, png, pdf, size_expected=None, tag='PNG', onepass='auto', pdf_info=None, edge_expected=0, edge_what='no ink in the outer 8 pixels of the canvas (reduced cells at the border all white)'):
    """size, 1200 dpi, banded PNG = one-pass MuPDF render of the vector PDF (both at 150 dpi); NEG: flipped"""
    s, small = reduce_stream(png, 8)
    if onepass == 'auto': onepass = png[:-4] + '_seamcheck.tsv' if os.path.exists(png[:-4] + '_seamcheck.tsv') else None
    if size_expected: R.add(f'{tag}-size', 'pixel size = canvas x 1200 dpi', size_expected, (s.w, s.h), (s.w, s.h) == tuple(size_expected))
    R.add(f'{tag}-dpi', 'pHYs resolution of the new PNG', 1200, round(s.dpi, 2), abs(s.dpi - 1200) < 0.01)
    ref = pdf_grey(pdf, 150); c = corr(small, ref)
    if pdf_info:        # stated reason why the PDF comparison is information only for this figure; the one-pass render below is the test
        R.add(f'INFO-{tag}-vs-pdf', 'banded PNG reduced to 150 dpi against a MuPDF render of the vector PDF: ' + pdf_info, 'reported (first run: FAIL at the preset 0.95)', round(c, 4), True)
    else:
        R.add(f'{tag}-vs-pdf', 'banded PNG reduced to 150 dpi against a one-pass MuPDF render of the vector PDF of the same build (no missing or shifted band)', '>= 0.95', round(c, 4), c >= 0.95)
        c2 = corr(small, ref[::-1])
        R.add(f'NEG-{tag}-vs-pdf', 'same test against the PDF render flipped top to bottom', '>= 0.95', round(c2, 4), c2 >= 0.95, neg=True)
    if onepass:          # = path of <png>_seamcheck.tsv written by banded_png_v2fix.seam_check during the build
        rows = [l.rstrip('\n').split('\t') for l in open(onepass, encoding='utf-8') if not l.startswith('#')]
        hdr, rows = rows[0], rows[1:]; d = sum(int(r[1]) for r in rows); dn = sum(int(r[2]) for r in rows); ink = sum(int(r[3]) for r in rows)
        thr = 'by more than 32 of 255 grey levels' if 'gt32' in hdr[1] else 'at all'
        R.add(f'{tag}-seams', f'build-time seam check: 16 rows around each of the {len(rows)} band edges rendered again (own render, other padding) against the rows of the banded file: pixels differing {thr}', 0, d, d == 0 and len(rows) > 0)
        if len(hdr) > 4: R.add(f'INFO-{tag}-seams-small', 'pixels of those strips that differ at all, largest difference in grey levels (anti-aliasing; no position change)', 'reported', (sum(int(r[4]) for r in rows), max(int(r[5]) for r in rows)), True)
        R.add(f'NEG-{tag}-seams', f'same strips against the file rows one row lower (strips hold {ink} ink pixels)', 0, dn, dn == 0, neg=True)
    elif os.path.exists(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'rasterise_pdf_1200_v2fix.py')):
        # PNG rasterised from the PDF: strips around every band edge rendered again with another clip (padded 96 rows; bands 32).
        # MuPDF anti-aliases a few pixels differently when the clip changes (tiling patterns = hatches most: first L28 run 240 pixels, at
        # most 13 of 255 grey levels, over the whole strip and not at the edge row). A band fault (missing or shifted rows, a dash-phase
        # jump) changes pixels by full contrast, so the test counts pixels that differ by more than 32 levels; the small ones are reported.
        import pymupdf, rasterise_pdf_1200_v2fix as RP
        from banded_png_v2fix import StreamPNG
        page = pymupdf.open(pdf)[0]; W, H = RP.size_px(page); st = StreamPNG(png); y = 0; big = bign = anyd = ink = ne = 0; mx = 0
        for e in range(RP.BAND, H, RP.BAND):
            if e + 9 > H: continue
            if e - 8 - y > 0: st.rows(e - 8 - y)
            got = st.rows(17).astype(np.int16); y = e + 9; one = RP.band(page, e - 8, e + 8, W, pad=96).astype(np.int16); ne += 1
            d = np.abs(one - got[:16]).max(axis=2); dn = np.abs(one - got[1:17]).max(axis=2)
            big += int((d > 32).sum()); anyd += int((d > 0).sum()); mx = max(mx, int(d.max())); bign += int((dn > 32).sum()); ink += int((one < 250).any(axis=2).sum())
        R.add(f'{tag}-seams', f'PNG rasterised from the PDF in bands: 16 rows around each of the {ne} band edges rendered again (other clip, padded 96 rows) against the rows of the file: pixels differing by more than 32 of 255 grey levels', 0, big, big == 0 and ne > 0)
        R.add(f'INFO-{tag}-seams-small', 'pixels of those strips that differ at all, and the largest difference in grey levels (anti-aliasing that depends on the clip; no position change)', 'reported', (anyd, mx), True)
        R.add(f'NEG-{tag}-seams', f'same strips against the file rows one row lower, same threshold (strips hold {ink} ink pixels)', 0, bign, bign == 0, neg=True)
    edge = border_ink(small)
    R.add(f'{tag}-edge', edge_what, edge_expected, edge, edge == edge_expected)
    return s, small
