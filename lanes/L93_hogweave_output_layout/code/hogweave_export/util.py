"""Small helpers: tables, hashes, FASTA by index, GFF3 attributes. No project path lives here."""
import os, re, glob, hashlib, shutil, csv, json, urllib.parse

csv.field_size_limit(10 ** 9)
HAPNAME = {"Gar": "C. gariepinus haplotype", "Mac": "C. macrocephalus haplotype"}


def newest(pattern, must=None):
    """newest file matching a glob pattern (by name, then mtime); '' when none."""
    fs = [f for f in glob.glob(pattern) if (must is None or must(f))]
    fs.sort(key=lambda f: (os.path.getmtime(f), f))
    return fs[-1] if fs else ""


def read_tsv(path, gz=None):
    """rows as dicts; lines starting with # are comments; every value a string ('' when missing)."""
    import gzip
    op = gzip.open if (gz or str(path).endswith(".gz")) else open
    with op(path, "rt", encoding="utf-8", errors="replace", newline="") as fh:
        lines = (l for l in fh if not l.startswith("#"))
        rd = csv.reader(lines, delimiter="\t", quoting=csv.QUOTE_NONE)
        try:
            head = next(rd)
        except StopIteration:
            return []
        out = []
        for r in rd:
            if not r:
                continue
            if len(r) < len(head):
                r = r + [""] * (len(head) - len(r))
            out.append(dict(zip(head, r)))
        return out


def lines(path, errors="replace"):
    """lines of a text file (plain or .gz); the file is closed at the end"""
    import gzip
    op = gzip.open if str(path).endswith(".gz") else open
    with op(path, "rt", encoding="utf-8", errors=errors) as fh:
        for l in fh:
            yield l


def read_text(path):
    with open(path, encoding="utf-8", errors="replace") as fh:
        return fh.read()


def read_json(path):
    with open(path, encoding="utf-8") as fh:
        return json.load(fh)


def write_json(path, obj, indent=1):
    with open(path + ".part", "w", encoding="utf-8", newline="\n") as fh:
        json.dump(obj, fh, indent=indent)
    replace(path + ".part", path)


def yn(v):
    """'True' / 'False' / 'true' / 'false' of a source table -> yes / no; any other value unchanged"""
    return {"true": "yes", "false": "no"}.get(str(v).lower(), v)


def comments(path, n=6):
    out = []
    with open(path, encoding="utf-8", errors="replace") as fh:
        for l in fh:
            if not l.startswith("#"):
                break
            out.append(l.rstrip("\n"))
            if len(out) >= n:
                break
    return out


def replace(tmp, path, tries=40):
    """os.replace that waits when another process (virus scanner, indexer) holds the target for a moment (Windows error 32 / 5)"""
    import time
    for i in range(tries):
        try:
            os.replace(tmp, path)
            return
        except PermissionError:
            if i == tries - 1:
                raise
            time.sleep(0.25 + 0.05 * i)


def clean(v):
    if v is None:
        return ""
    if isinstance(v, bool):
        return "yes" if v else "no"
    if isinstance(v, float):
        return ("%.6g" % v)
    if v in ("True", "False"):          # booleans of the source tables: yes / no in every table of the export
        return "yes" if v == "True" else "no"
    return str(v).replace("\t", " ").replace("\r", " ").replace("\n", " ")


def write_tsv(path, rows, cols, header_comments=()):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    tmp = path + ".part"
    with open(tmp, "w", encoding="utf-8", newline="\n") as fh:
        for c in header_comments:
            fh.write("# " + c + "\n")
        fh.write("\t".join(cols) + "\n")
        for r in rows:
            fh.write("\t".join(clean(r.get(c, "")) for c in cols) + "\n")
    replace(tmp, path)
    return path


def write_text(path, text):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path + ".part", "w", encoding="utf-8", newline="\n") as fh:
        fh.write(text)
    replace(path + ".part", path)
    return path


def filehash(path, algo="md5"):
    h = hashlib.new(algo)
    with open(path, "rb") as fh:
        for b in iter(lambda: fh.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


_MD5 = {}


def md5_cached(path):
    """md5 of a source file, once per process (large inputs: genome, GFF3)."""
    k = (path, os.path.getsize(path), int(os.path.getmtime(path)))
    if k not in _MD5:
        _MD5[k] = filehash(path)
    return _MD5[k]


def copy_file(src, dst):
    """copy (Windows: no links); skip when the target has the same size and is not older."""
    os.makedirs(os.path.dirname(dst), exist_ok=True)
    if os.path.exists(dst) and os.path.getsize(dst) == os.path.getsize(src) and os.path.getmtime(dst) >= os.path.getmtime(src):
        return dst
    shutil.copy2(src, dst)
    return dst


def slug(s, n=40):
    s = re.sub(r"[^A-Za-z0-9.+-]+", "_", str(s)).strip("_")
    return s[:n].rstrip("_")


def lg(chrom):
    m = re.search(r"LG(\d+)", chrom or "")
    return "LG" + m.group(1) if m else str(chrom)


def mb(a, b):
    return "%.2f-%.2f Mb" % (int(a) / 1e6, int(b) / 1e6)


def natkey(s):
    return [int(t) if t.isdigit() else t for t in re.split(r"(\d+)", str(s))]


# ---------------------------------------------------------------- FASTA by .fai
CACHE_DIR = ""          # set from the paths file (cache_dir); '' = a folder of the system temp directory


def cache_dir():
    import tempfile
    d = CACHE_DIR or os.path.join(tempfile.gettempdir(), "hogweave_export_cache")
    os.makedirs(d, exist_ok=True)
    return d


def fai_path(fasta):
    """the index of a FASTA: <fasta>.fai beside it when it exists, else one built in the cache folder (nothing is ever written beside an input); '' when there is no FASTA"""
    if not fasta or not os.path.exists(fasta):
        return ""
    if os.path.exists(fasta + ".fai"):
        return fasta + ".fai"
    key = hashlib.md5((os.path.abspath(fasta) + "|%d|%d" % (os.path.getsize(fasta), int(os.path.getmtime(fasta)))).encode("utf-8")).hexdigest()[:12]
    fai = os.path.join(cache_dir(), os.path.basename(fasta) + "." + key + ".fai")
    if not os.path.exists(fai):
        build_fai(fasta, fai)
    return fai


def build_fai(fasta, fai):
    rows = []
    with open(fasta, "rb") as fh:
        name = None; off = 0; ln = 0; lb = lw = 0; start = 0; short = False
        for line in fh:
            if line.startswith(b">"):
                if name is not None:
                    rows.append((name, ln, start, lb, lw))
                name = line[1:].split()[0].decode(); ln = 0; lb = lw = 0; start = off + len(line); short = False
            else:
                s = line.rstrip(b"\r\n")
                if lb == 0:
                    lb, lw = len(s), len(line)
                elif s and (short or len(s) > lb):
                    raise SystemExit(f"{fasta}: lines of sequence {name} have different lengths: no index can be built (rewrite the FASTA with one line length)")
                short = len(s) != lb or len(line) != lw
                ln += len(s)
            off += len(line)
        if name is not None:
            rows.append((name, ln, start, lb, lw))
    write_text(fai, "".join("\t".join(map(str, r)) + "\n" for r in rows))


def fai_lengths(fasta):
    f = fai_path(fasta); out = {}
    if f:
        for l in lines(f):
            p = l.rstrip("\n").split("\t")
            if len(p) >= 2:
                out[p[0]] = int(p[1])
    return out


class Fasta:
    def __init__(self, path):
        self.path = path
        self.idx = {}
        for l in lines(fai_path(path)):
            p = l.rstrip("\n").split("\t")
            if len(p) >= 5:
                self.idx[p[0]] = (int(p[1]), int(p[2]), int(p[3]), int(p[4]))
        self.fh = open(path, "rb")          # closed by close()

    def length(self, chrom):
        return self.idx[chrom][0]

    def fetch(self, chrom, start1, end1):
        """1-based closed interval, clipped at the sequence ends; upper case kept as in the file."""
        ln, off, lb, lw = self.idx[chrom]
        a = max(1, int(start1)); b = min(ln, int(end1))
        if b < a:
            return ""
        s0 = a - 1
        p0 = off + (s0 // lb) * lw + (s0 % lb)
        p1 = off + ((b - 1) // lb) * lw + ((b - 1) % lb) + 1
        self.fh.seek(p0)
        return self.fh.read(p1 - p0).replace(b"\n", b"").replace(b"\r", b"").decode()

    def close(self):
        self.fh.close()


_COMP = str.maketrans("ACGTNacgtnRYKMSWrykmsw", "TGCANtgcanYRMKSWyrmksw")


def revcomp(s):
    return s.translate(_COMP)[::-1]


_B = "TCAG"
_AA = "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"
CODON = {a + b + c: _AA[16 * i + 4 * j + k] for i, a in enumerate(_B) for j, b in enumerate(_B) for k, c in enumerate(_B)}


def translate(cds):
    s = cds.upper()
    return "".join(CODON.get(s[i:i + 3], "X") for i in range(0, len(s) - len(s) % 3, 3))


def fasta_wrap(seq, w=60):
    return "\n".join(seq[i:i + w] for i in range(0, len(seq), w))


# ---------------------------------------------------------------- GFF3
def gff_attrs(s):
    d = {}
    for kv in s.strip().split(";"):
        if "=" in kv:
            k, v = kv.split("=", 1)
            d[k] = v
    return d


def gff_enc(v):
    """percent-encoding of the reserved characters of GFF3 column 9"""
    return urllib.parse.quote(str(v), safe=" :/()[]+-_.|*#@!?'<>\"")


def gff_fmt(pairs):
    return ";".join(f"{k}={gff_enc(v)}" for k, v in pairs if v not in (None, ""))
