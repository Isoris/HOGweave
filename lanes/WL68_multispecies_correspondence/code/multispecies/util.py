"""Small helpers: tables, memory gate, md5, GFF3 attributes. Standard library only."""
import gzip, hashlib, json, os, time


def free_gb():
    try:
        import ctypes

        class MS(ctypes.Structure):
            _fields_ = [("dwLength", ctypes.c_ulong), ("dwMemoryLoad", ctypes.c_ulong), ("ullTotalPhys", ctypes.c_ulonglong),
                        ("ullAvailPhys", ctypes.c_ulonglong), ("a", ctypes.c_ulonglong), ("b", ctypes.c_ulonglong),
                        ("c", ctypes.c_ulonglong), ("d", ctypes.c_ulonglong), ("e", ctypes.c_ulonglong)]
        m = MS(); m.dwLength = ctypes.sizeof(MS); ctypes.windll.kernel32.GlobalMemoryStatusEx(ctypes.byref(m))
        return m.ullAvailPhys / 2 ** 30
    except Exception:
        return float("nan")


def memory_gate(min_gb=1.2, log=print, wait_s=30, max_waits=60):
    """machine rule: start at >= min_gb free; waits, then starts and says so"""
    for i in range(max_waits):
        f = free_gb()
        if not (f < min_gb):
            break
        if i == 0:
            log("free memory %.2f GB: waiting for %.1f GB" % (f, min_gb))
        time.sleep(wait_s)
    log("free memory %.2f GB" % free_gb())


def opn(path, mode="rt"):
    if str(path).endswith(".gz"):
        return gzip.open(path, mode, encoding="utf-8", newline="")
    return open(path, mode, encoding="utf-8", newline="")


def read_tsv(path):
    """rows as dicts; lines that start with # before the header are comments"""
    cols = None
    with opn(path) as fh:
        for line in fh:
            line = line.rstrip("\r\n")
            if cols is None:
                if line.startswith("#"):
                    continue
                cols = line.split("\t")
                continue
            if not line:
                continue
            f = line.split("\t")
            yield dict(zip(cols, f + [""] * (len(cols) - len(f))))


def cell(v):
    if v is None:
        return ""
    if isinstance(v, bool):
        return "yes" if v else "no"
    if isinstance(v, float):
        return "%.6g" % v
    if isinstance(v, (dict, list, tuple)):
        return json.dumps(v, ensure_ascii=False, sort_keys=True)
    return str(v).replace("\t", " ").replace("\r", " ").replace("\n", " ")


def write_tsv(path, rows, cols, comments=(), prov=None, maturity=None):
    """`#weave-provenance: {json}` line (if given), # comment lines, header, rows; LF; written through .part. -> n rows"""
    os.makedirs(os.path.dirname(os.path.abspath(path)), exist_ok=True)
    tmp = path + ".part"
    n = 0
    if maturity:
        from . import maturity as M
        comments = list(comments) + [M.header(maturity)]
        if prov is not None:
            prov = dict(prov, maturity=M.label(maturity))
    with open(tmp, "w", encoding="utf-8", newline="\n") as fh:
        if prov is not None:
            fh.write("#weave-provenance: " + json.dumps(prov, ensure_ascii=False, sort_keys=True) + "\n")
        for c in comments:
            fh.write("# " + str(c).replace("\n", " ") + "\n")
        fh.write("\t".join(cols) + "\n")
        for r in rows:
            fh.write("\t".join(cell(r.get(c, "")) for c in cols) + "\n")
            n += 1
    os.replace(tmp, path)
    return n


def md5_file(path):
    h = hashlib.md5()
    with open(path, "rb") as fh:
        for b in iter(lambda: fh.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def gff_attrs(col9):
    d = {}
    for kv in col9.strip().split(";"):
        k, s, v = kv.partition("=")
        if s:
            d[k] = v
    return d


def load_json(path):
    with open(path, encoding="utf-8") as fh:
        return json.load(fh)


def overlap(a0, a1, b0, b1):
    return max(0, min(a1, b1) - max(a0, b0))


def write_manifest(out_dir, tool_line):
    """MANIFEST.tsv (file, maturity, bytes, md5) and MATURITY.tsv of an output folder"""
    import os
    from . import maturity as M
    rows = []
    for root, _d, files in os.walk(out_dir):
        for f in sorted(files):
            rel = os.path.relpath(os.path.join(root, f), out_dir).replace("\\", "/")
            if rel in ("MANIFEST.tsv",) or rel.endswith(".part"):
                continue
            p = os.path.join(root, f)
            rows.append(dict(file=rel, maturity=M.of_file(rel) or "not an export (run record)", bytes=os.path.getsize(p), md5=md5_file(p)))
    write_tsv(os.path.join(out_dir, "MATURITY.tsv"), M.rows(), M.COLS, [tool_line, "one label per step, export and feature"])
    rows.sort(key=lambda r: r["file"])
    write_tsv(os.path.join(out_dir, "MANIFEST.tsv"), rows, ["file", "maturity", "bytes", "md5"], [tool_line])
    return rows
