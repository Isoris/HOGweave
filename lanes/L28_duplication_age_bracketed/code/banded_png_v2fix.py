"""Banded 1200-dpi PNG writer for matplotlib figures (figure-fix lane, 2026-12-02).
The figure is rendered band by band (savefig with a band Bbox), each band is streamed into one PNG (RGB, 8 bit,
filter 0, pHYs = dpi). Peak RAM = one band, not the page. Before each band the free physical RAM is checked.
Also: stream reader for PNGs written here (rows on demand), used by the verify scripts."""
import ctypes, io, struct, time, zlib
import numpy as np
from matplotlib.transforms import Bbox


def free_gb():
    class MS(ctypes.Structure):
        _fields_ = [('dwLength', ctypes.c_ulong), ('dwMemoryLoad', ctypes.c_ulong)] + \
                   [(n, ctypes.c_ulonglong) for n in ('ullTotalPhys', 'ullAvailPhys', 'ullTotalPageFile', 'ullAvailPageFile',
                                                      'ullTotalVirtual', 'ullAvailVirtual', 'ullAvailExtendedVirtual')]
    m = MS(); m.dwLength = ctypes.sizeof(MS); ctypes.windll.kernel32.GlobalMemoryStatusEx(ctypes.byref(m))
    return m.ullAvailPhys / 2 ** 30


def wait_ram(min_gb=0.8, tries=360, pause=10):
    for _ in range(tries):
        f = free_gb()
        if f >= min_gb: return f
        time.sleep(pause)
    raise MemoryError(f'free RAM {free_gb():.2f} GB stayed below {min_gb} GB: render not started')


def _chunk(fh, tag, data):
    fh.write(struct.pack('>I', len(data)) + tag + data + struct.pack('>I', zlib.crc32(tag + data) & 0xffffffff))


def render_region(fig, dpi, x0, y0, x1, y1):
    """RGB array of the figure region given in pixels from the top-left corner (one pass)."""
    W_in, H_in = fig.get_size_inches()
    e = 1e-7
    bb = Bbox.from_extents(x0 / dpi - e, H_in - y1 / dpi - e, x1 / dpi + e, H_in - y0 / dpi + e)
    buf = io.BytesIO(); fig.savefig(buf, format='rgba', dpi=dpi, bbox_inches=bb, pad_inches=0)
    raw = np.frombuffer(buf.getvalue(), np.uint8)
    w, h = x1 - x0, y1 - y0
    if raw.size != w * h * 4:
        raise ValueError(f'band size mismatch: {raw.size} bytes for {w} x {h}')
    a = raw.reshape(h, w, 4)
    if (a[:, :, 3] != 255).any():                       # area outside the figure or transparent: put on white
        al = a[:, :, 3:4].astype(np.uint16)
        return ((a[:, :, :3].astype(np.uint16) * al + 255 * (255 - al)) // 255).astype(np.uint8)
    return a[:, :, :3]


def save_banded(fig, path, dpi=1200, band_px=1000, region=None, min_gb=0.8, log=print, pad=160):
    """region = (x0, y0, x1, y1) in pixels from the top-left, default = the whole figure.
    Every band is rendered with `pad` extra pixel rows above and below (cut off before writing): Agg draws a marker that is cut by the
    canvas edge through another code path than a marker inside the canvas, so a kept row must not lie at a render edge (first run of
    TRNA1 without padding: 213 pixels differed at one band edge). NOT cured by padding: the dash phase of dashed lines and the origin
    of hatch patterns depend on where the render clips them; figures with dashed lines or hatches that cross band edges are rasterised
    from their vector PDF instead (rasterise_pdf_1200_v2fix.py). seam_check() tests every band edge either way."""
    W_in, H_in = fig.get_size_inches()
    W, H = int(round(W_in * dpi)), int(round(H_in * dpi))
    x0, y0, x1, y1 = region or (0, 0, W, H)
    w, h = x1 - x0, y1 - y0
    comp = zlib.compressobj(6)
    with open(path, 'wb') as fh:
        fh.write(b'\x89PNG\r\n\x1a\n')
        _chunk(fh, b'IHDR', struct.pack('>IIBBBBB', w, h, 8, 2, 0, 0, 0))
        ppm = int(round(dpi / 0.0254))
        _chunk(fh, b'pHYs', struct.pack('>IIB', ppm, ppm, 1))
        for b0 in range(y0, y1, band_px):
            b1 = min(y1, b0 + band_px)
            f = wait_ram(min_gb)
            a0, a1 = max(0, b0 - pad), min(H, b1 + pad)
            a = render_region(fig, dpi, x0, a0, x1, a1)[b0 - a0:b0 - a0 + (b1 - b0)]
            rows = np.zeros((b1 - b0, 1 + w * 3), np.uint8); rows[:, 1:] = a.reshape(b1 - b0, w * 3)
            d = comp.compress(rows.tobytes())
            if d: _chunk(fh, b'IDAT', d)
            del a, rows
            log(f'  band rows {b0}-{b1} of {y1} (free RAM before band {f:.2f} GB)')
        d = comp.flush()
        if d: _chunk(fh, b'IDAT', d)
        _chunk(fh, b'IEND', b'')
    return w, h


def seam_check(fig, png, dpi=1200, band_px=1000, region=None, log=print):
    """After save_banded: the 16 pixel rows around every band edge are rendered again in ONE pass (a strip that holds the edge in its
    middle) and compared with the rows of the file. Writes <png>_seamcheck.tsv: one row per band edge (pixels that differ, must be 0)
    and a NEG value per edge (the same strip against the file rows one row lower, must differ wherever the strip holds ink)."""
    W_in, H_in = fig.get_size_inches(); W, H = int(round(W_in * dpi)), int(round(H_in * dpi))
    x0, y0, x1, y1 = region or (0, 0, W, H); s = StreamPNG(png); y = 0; rows = []
    for e in range(y0 + band_px, y1, band_px):
        if e + 9 > y1: continue
        if e - 8 - y0 - y > 0: s.rows(e - 8 - y0 - y)
        got = s.rows(17); y = e + 9 - y0
        wait_ram(0.8); c0, c1 = max(0, e - 8 - 320), min(H, e + 8 + 320)          # strip rendered with 320 rows of padding (bands: 160)
        one = render_region(fig, dpi, x0, c0, x1, c1)[e - 8 - c0:e - 8 - c0 + 16]
        dd = np.abs(one.astype(np.int16) - got[:16].astype(np.int16)).max(axis=2); dn = np.abs(one.astype(np.int16) - got[1:17].astype(np.int16)).max(axis=2)
        rows.append((e, int((dd > 32).sum()), int((dn > 32).sum()), int((one < 250).any(axis=2).sum()), int((dd > 0).sum()), int(dd.max())))
    with open(png[:-4] + '_seamcheck.tsv', 'w', encoding='utf-8', newline='\n') as o:
        o.write('# band edges of ' + png + ' (band height %d px): 16 rows around each edge rendered again (own render, padded 320 rows; bands are padded 160) against the banded file\n' % band_px)
        o.write('# a band fault changes pixels by full contrast: counted = pixels that differ by more than 32 of 255 grey levels; smaller differences (anti-aliasing) are listed\n')
        o.write('band_edge_row\tpixels_differing_gt32\tNEG_pixels_differing_gt32_when_file_rows_are_taken_one_row_lower\tink_pixels_in_strip\tpixels_differing_any\tlargest_difference_levels\n')
        for r in rows: o.write('%d\t%d\t%d\t%d\t%d\t%d\n' % r)
    log('seam check: %d band edges, pixels differing by > 32 levels %d (NEG, one row lower: %d); differing at all %d, largest %d levels' % (len(rows), sum(r[1] for r in rows), sum(r[2] for r in rows), sum(r[4] for r in rows), max([r[5] for r in rows] or [0])))
    return rows


class StreamPNG:
    """Row-stream reader for RGB 8-bit PNGs with filter 0 on every row (as written by save_banded)."""

    def __init__(self, path):
        self.fh = open(path, 'rb'); assert self.fh.read(8) == b'\x89PNG\r\n\x1a\n'
        self.dec = zlib.decompressobj(); self.buf = b''; self.dpi = None; self.done = False
        tag, data = self._next(); assert tag == b'IHDR'
        self.w, self.h, bd, ct = struct.unpack('>IIBB', data[:10]); assert (bd, ct) == (8, 2)
        self.row = 1 + self.w * 3; self.y = 0

    def _next(self):
        n, tag = struct.unpack('>I4s', self.fh.read(8)); data = self.fh.read(n); self.fh.read(4)
        return tag, data

    def rows(self, n):
        need = n * self.row
        while len(self.buf) < need and not self.done:
            tag, data = self._next()
            if tag == b'pHYs': self.dpi = struct.unpack('>I', data[:4])[0] * 0.0254
            elif tag == b'IDAT': self.buf += self.dec.decompress(data)
            elif tag == b'IEND': self.done = True
        a = np.frombuffer(self.buf[:need], np.uint8).reshape(-1, self.row); self.buf = self.buf[need:]
        assert not a[:, 0].any(), 'filter byte not 0'
        self.y += a.shape[0]
        return a[:, 1:].reshape(a.shape[0], self.w, 3)
