"""TSV in / out with '#' header lines, md5, small statistics. No pandas."""
import csv, hashlib, os, statistics

csv.field_size_limit(1 << 30)


def read_tsv(path):
    """-> (comment lines without the '#', rows as dicts). Lines starting with '#' are comments."""
    com, body = [], []
    with open(path, encoding="utf-8", newline="") as f:
        for l in f:
            (com if l.startswith("#") else body).append(l)
    rows = list(csv.DictReader(body, delimiter="\t"))
    return [c[1:].strip() for c in com], rows


def cell(v):
    if isinstance(v, bool):
        return "True" if v else "False"
    if isinstance(v, (list, tuple, set)):
        return ";".join(str(x) for x in (sorted(v) if isinstance(v, set) else v))
    if isinstance(v, float):
        return f"{v:.4f}".rstrip("0").rstrip(".") if v == v else "NA"
    return "" if v is None else str(v)


def write_tsv(path, rows, cols, header=()):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, "w", encoding="utf-8", newline="") as f:
        for h in header:
            f.write("# " + str(h).replace("\n", " ") + "\n")
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        w.writerow(cols)
        for r in rows:
            w.writerow([cell(r.get(c, "")) for c in cols])
    return path


def md5(path, n=None):
    h = hashlib.md5()
    with open(path, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()[:n] if n else h.hexdigest()


def dispersion(values):
    """n, median, quartiles, min, max, mean, sd of a list of numbers (dispersion goes with every estimate)"""
    v = sorted(float(x) for x in values)
    if not v:
        return dict(n=0, median="NA", q1="NA", q3="NA", min="NA", max="NA", mean="NA", sd="NA")
    q = statistics.quantiles(v, n=4, method="inclusive") if len(v) > 1 else [v[0]] * 3
    return dict(n=len(v), median=statistics.median(v), q1=q[0], q3=q[2], min=v[0], max=v[-1], mean=statistics.fmean(v),
                sd=statistics.stdev(v) if len(v) > 1 else 0.0)
