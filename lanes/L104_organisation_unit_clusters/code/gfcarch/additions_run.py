"""gfcarch 0.2.0 additions: reading a FINISHED gfcarch run and writing the new tables (A1-A10, flags, validation tests,
plot-ready tables). Read-only on the run folder and on every other lane. One process, no worker pool; large inputs are read
per chromosome / per cluster interval; every long step checkpoints per cluster (JSON lines on D:) and resumes.

Steps (each can be run alone, `--steps`):
  path      A1 multi-family composition, A2 subarrays, A3 density gradient, A10, A9 intra-cluster SD blocks, integrity (L08
            states), A5 TE interruptions                                    -> additions_features (part), segments, TE units, SD blocks
  spacer    A4 spacer / gene-body k-mer sharing + neighbour alignment        -> spacer pair table (D:), features
  matrix    A8 ordered protein-similarity matrix per cluster                -> long table (D:)
  flags     pattern flags of both lists, overlaps, family profiles, Gar-Mac agreement
  family    A6 same-family independent clusters vs permuted labels
  damage    A7 element removal on the real loci
  sens      shape model with the added features (does the continuum verdict change?)
  named     the named loci (ordered matrices + gene strips)
  plot      plot-ready tables for the five figure blocks"""
import ctypes
import hashlib
import json
import math
import os
import random
import re
import time

import numpy as np
import pandas as pd

from . import additions as A
from . import additions_fix as X
from . import features as F
from . import shape as SH
from .paths import members
from .pipeline import write_tsv as _write_tsv_010


def _retry(fn, *a, **k):
    """a file just written can be held for a moment by another process (virus scanner) on this machine {environment}:
    PermissionError on rename is retried, 8 times, 3 s apart"""
    for i in range(8):
        try:
            return fn(*a, **k)
        except PermissionError:
            if i == 7:
                raise
            time.sleep(3)


def write_tsv(*a, **k):
    return _retry(_write_tsv_010, *a, **k)


def replace(src, dst):
    return _retry(os.replace, src, dst)

FASTA = {"Gar": r"D:\fClaHyb_v1.0.2_2026-11-29\fClaHyb_v1.0.2_Gar_LG.fa", "Mac": r"D:\fClaHyb_v1.0.2_2026-11-29\fClaHyb_v1.0.2_Mac_LG.fa"}
TE_DIR = r"D:\_WL25_L03_TE_joint_hits_2026-12-01"
W34_COPIES = r"F:\data\manuscript_ready\_worklines_2026-11-26\W34_copy_decomposition_TMUDR\work\01_copies.tsv"
# L104 CHANGE (2026-12-02): the SD layer is the SD output set of lane L95 (1-based closed; provisional, SD pairs not frozen).
# Lane L21 read F:\data\_WL_GFC_SD_closure_2026-11-29\L04_SD_pair_groups\RESULTS\D09_SD_pairs_with_group_2026-11-29.tsv
SD_PAIRS = r"D:\_WL_GFC_SD_closure_2026-11-29_data\L95_2026-12-02\SD_out\tables\sd_pairs.tsv"
SD_LABEL = "SD output set of lane L95 (sd_pairs.tsv, 2 Dec 2026): provisional, SD pairs not frozen"
L08_COPIES = [r"F:\data\_WL_GFC_SD_closure_2026-11-29\L08_copy_catalogue_hog_graph\RESULTS\tree_inputs_TRIM_CTL_2026-11-29\TRIM_candidates.tsv",
              r"F:\data\_WL_GFC_SD_closure_2026-11-29\L08_copy_catalogue_hog_graph\RESULTS\tree_inputs_TRIM_CTL_2026-11-29\CTL_candidates.tsv"]
NAMED = {"TRIM16-like": "trim16|tripartite motif-containing 16", "C-type lectin": "c-type lectin", "hatching enzyme": "hatching enzyme",
         "H2B": "h2b", "5S rDNA": r"\b5s\b|5s ribosomal", "miR-430": "mir-430|mir430"}
ALL_STEPS = ["path", "spacer", "matrix", "flags", "family", "damage", "sens", "named", "plot"]


def free_mb():
    class MS(ctypes.Structure):
        _fields_ = [("dwLength", ctypes.c_ulong), ("dwMemoryLoad", ctypes.c_ulong), ("ullTotalPhys", ctypes.c_ulonglong),
                    ("ullAvailPhys", ctypes.c_ulonglong), ("ullTotalPageFile", ctypes.c_ulonglong), ("ullAvailPageFile", ctypes.c_ulonglong),
                    ("ullTotalVirtual", ctypes.c_ulonglong), ("ullAvailVirtual", ctypes.c_ulonglong), ("sullAvailExtendedVirtual", ctypes.c_ulonglong)]
    try:
        m = MS()
        m.dwLength = ctypes.sizeof(MS)
        ctypes.windll.kernel32.GlobalMemoryStatusEx(ctypes.byref(m))
        return m.ullAvailPhys / 1048576
    except Exception:
        return float("nan")


class LowMemory(RuntimeError):
    pass


def read_tsv(p, **kw):
    return pd.read_csv(p, sep="\t", comment="#", low_memory=False, **kw)


def qs(v):
    """median, q25, q75, q95 of a list; NaN for an empty list (no warning)"""
    v = np.asarray([x for x in v if x == x], dtype=float)
    if not len(v):
        return (float("nan"),) * 4
    return float(np.median(v)), float(np.percentile(v, 25)), float(np.percentile(v, 75)), float(np.percentile(v, 95))


def read_tsv_or_none(p, **kw):
    try:
        return read_tsv(p, **kw)
    except pd.errors.EmptyDataError:
        return None


def fnum(x):
    try:
        return float(x)
    except (TypeError, ValueError):
        return float("nan")


# ------------------------------------------------------------------------------------------------ inputs
class Fasta:
    def __init__(self, path):
        self.path = path
        self.fai = {}
        with open(path + ".fai") as fh:
            for line in fh:
                n, ln, off, lb, lw = line.split("\t")[:5]
                self.fai[n] = (int(ln), int(off), int(lb), int(lw))

    def fetch(self, ch, s, e):
        ln, off, lb, lw = self.fai[ch]
        s, e = max(0, s), min(ln, e)
        if e <= s:
            return ""
        with open(self.path, "rb") as fh:
            fh.seek(off + s // lb * lw + s % lb)
            raw = fh.read((e - s) // lb * lw + lw + lb)
        return raw.replace(b"\n", b"").replace(b"\r", b"")[:e - s].decode().upper()


class TEHits:
    """joint-library RepeatMasker hits, one .npz per chromosome (arrays b, e = 1-based inclusive start / end of the .out file;
    ent = index into entries.txt; div = divergence %). Coordinate frame: the hits were made on fClaHyb v1.0; v1.0.2 keeps every
    coordinate and only replaces two LG15 intervals by N (checked here: chromosome length of the npz = length in the v1.0.2 .fai).
    Alternative input: a BED file (chrom, start0, end, name[, divergence]) through `bed=`."""

    def __init__(self, folder=None, bed=None):
        self.files, self.cache, self.bed = {}, {}, None
        self.entries = []
        if bed:
            d = {}
            with open(bed) as fh:
                for line in fh:
                    if line.startswith(("#", "track")) or not line.strip():
                        continue
                    c = line.rstrip("\n").split("\t")
                    d.setdefault(c[0], []).append((int(c[1]), int(c[2]), c[3] if len(c) > 3 else "TE", fnum(c[4]) if len(c) > 4 else float("nan")))
            self.bed = {k: sorted(v) for k, v in d.items()}
            return
        if folder and os.path.isdir(folder):
            ep = os.path.join(folder, "entries.txt")
            if os.path.exists(ep):
                self.entries = open(ep).read().split()
            for f in sorted(os.listdir(folder)):
                if f.endswith(".npz"):
                    with np.load(os.path.join(folder, f), allow_pickle=False) as z:
                        self.files[str(z["chrom"][0])] = (os.path.join(folder, f), int(z["length"][0]))

    def available(self, chrom):
        return chrom in self.files or (self.bed is not None and chrom in self.bed)

    def _load(self, chrom):
        if chrom not in self.cache:
            self.cache.clear()                      # one chromosome in memory at a time
            if self.bed is not None:
                v = self.bed.get(chrom, [])
                s = np.array([x[0] for x in v], dtype=np.int64)
                e = np.array([x[1] for x in v], dtype=np.int64)
                ent = [x[2] for x in v]
                dv = np.array([x[3] for x in v], dtype=float)
                ln = int(e.max()) if len(e) else 0
            else:
                with np.load(self.files[chrom][0], allow_pickle=False) as z:
                    s, e, dv, en = z["b"].astype(np.int64) - 1, z["e"].astype(np.int64), z["div"].astype(float), z["ent"]
                o = np.argsort(s, kind="stable")
                s, e, dv, en = s[o], e[o], dv[o], en[o]
                ent = en
                ln = self.files[chrom][1]
            mg = A.merge_intervals(zip(s.tolist(), e.tolist()))
            share = sum(b - a for a, b in mg) / ln if ln else float("nan")
            self.cache[chrom] = (s, e, dv, ent, int((e - s).max()) if len(s) else 0, share)
        return self.cache[chrom]

    def chrom_share(self, chrom):
        return self._load(chrom)[5]

    def hits(self, chrom, lo, hi):
        s, e, dv, ent, mx, _ = self._load(chrom)
        i0 = int(np.searchsorted(s, lo - mx, side="left"))
        i1 = int(np.searchsorted(s, hi, side="left"))
        out = []
        for i in range(i0, i1):
            if e[i] > lo:
                name = ent[i] if self.bed is not None else (self.entries[int(ent[i])] if self.entries else str(int(ent[i])))
                out.append((int(s[i]), int(e[i]), name, float(dv[i])))
        return out


class Store:
    """the pair store of the 0.1.0 runs (one .npz per family: ids 'hap|gene', identity, coverage, sim)"""

    def __init__(self, cache_dir, align_cfg):
        self.dir = cache_dir
        self.akey = hashlib.sha1(repr(sorted(align_cfg.items())).encode()).hexdigest()[:8]
        self.fam, self.cur = None, None

    def get(self, family_id):
        if not self.dir:
            return None
        if self.fam != family_id:
            safe = "".join(c if c.isalnum() else "_" for c in str(family_id))
            f = os.path.join(self.dir, f"simstore_{safe}_{self.akey}.npz")
            self.cur = None
            if os.path.exists(f):
                with np.load(f, allow_pickle=False) as z:
                    ids = [str(x) for x in z["ids"]]
                    self.cur = (dict((g, i) for i, g in enumerate(ids)), z["sim"], z["ident"], z["cov"])
            self.fam = family_id
        return self.cur

    def simfun(self, family_id, hap, what=1):
        st = self.get(family_id)
        if st is None:
            return None
        idx, mat = st[0], st[what]

        def sim(a, b):
            i, j = idx.get(f"{hap}|{a}"), idx.get(f"{hap}|{b}")
            return float("nan") if i is None or j is None else float(mat[i, j])
        return sim


class RunData:
    def __init__(self, run_dir, log=print):
        self.dir, self.log = run_dir, log
        self.name = os.path.basename(os.path.normpath(run_dir))
        with open(os.path.join(run_dir, "cluster_architecture_config_used.json"), encoding="utf-8") as fh:
            j = json.load(fh)
        self.cfg, self.version = j["config"], j["version"]
        ct = self.cfg["cluster_table"]
        self.label = f'{ct.get("version_label")} | {ct.get("rule_label")}'
        self.feat = read_tsv(os.path.join(run_dir, "cluster_architecture_features.tsv"))
        self.qc = read_tsv(os.path.join(run_dir, "cluster_architecture_qc_clusters.tsv"), keep_default_na=False).set_index("cluster_id")
        self.ext = read_tsv(os.path.join(run_dir, "cluster_architecture_external_annotations.tsv")).set_index("cluster_id")
        self.grid = [("%g" % x) for x in self.cfg["class_identity_grid"]]
        self.display = "%g" % self.cfg["class_display_identity"]
        self._units = self._labels = None
        self.haps = sorted(set(self.qc["hap"]))          # the project: ['Gar', 'Mac']
        self.store = Store(self.cfg.get("similarity_cache_dir") or (self.cfg.get("cache_dir") and os.path.join(self.cfg["cache_dir"], "similarity")), self.cfg["align"])

    def head(self, *more):
        return [f"{A.VERSION} | computed AFTER the run {self.name} ({self.version}) | cluster calls: {self.label}",
                "every setting is a PROPOSAL (block ADD / FLAG_RULES of gfcarch\\additions.py); first results on cluster tables that are superseded or not chosen: NOT numbers of record",
                "no orthogroup id is read here, BUT catalogue membership (M046: name + orthogroup rule, 17-species OrthoFinder run of the catalogue) put part of the members into these clusters: a catalogue rebuilt after a new OrthoFinder run changes these rows {data version}",
                *more]

    @property
    def units(self):
        if self._units is None:
            df = read_tsv(os.path.join(self.dir, "cluster_gene_path.tsv"), keep_default_na=False,
                          usecols=["cluster_id", "family_id", "haplotype", "chrom", "order", "unit_kind", "is_core", "start0", "end", "length_bp",
                                   "strand_chrom", "gene_id", "other_family_id", "flags", "detail"])
            df["is_core"] = df["is_core"].astype(str) == "True"
            for c in ("order", "start0", "end", "length_bp"):
                df[c] = df[c].astype(int)
            df = df.sort_values(["cluster_id", "order"])
            self._units = {c: g.to_dict("records") for c, g in df.groupby("cluster_id", sort=False)}
        return self._units

    @property
    def labels(self):
        """{cluster: {cutoff key: {gene: class}}} (grid cut-offs only)"""
        if self._labels is None:
            m = read_tsv(os.path.join(self.dir, "sequence_class_membership.tsv"), dtype={"cutoff_key": str, "gene_id": str, "class_label": str},
                         keep_default_na=False, usecols=["cluster_id", "gene_id", "cutoff_key", "class_label"])
            m = m[m.cutoff_key.isin(self.grid)]
            out = {}
            for c, k, g, l in zip(m.cluster_id, m.cutoff_key, m.gene_id, m.class_label):
                out.setdefault(c, {}).setdefault(k, {})[g] = l
            self._labels = out
        return self._labels

    def ids(self, min_members=3):
        """clusters counted once: not a second family label of a locus, not inside a masked interval, >= min_members"""
        out = []
        for c, q in self.qc.iterrows():
            if int(q["n_members_found"]) >= min_members and not q["excluded_interval"] and q["physical_locus_representative"] == c:
                out.append(c)
        return out

    def all_ids(self, min_members=3):
        """every cluster of the table with >= min_members outside masked intervals, second family labels of a locus included"""
        return [c for c, q in self.qc.iterrows() if int(q["n_members_found"]) >= min_members and not q["excluded_interval"]]

    def meta(self, c):
        q = self.qc.loc[c]
        e = self.ext.loc[c] if c in self.ext.index else {}
        return dict(cluster_id=c, family_id=q["family_id"], family_name=e.get("family_name", ""), hap=q["hap"], chrom=e.get("chrom", ""),
                    start=e.get("start", ""), end=e.get("end", ""), n_members=int(q["n_members_found"]))

    def sim(self, c):
        q = self.qc.loc[c]
        return self.store.simfun(q["family_id"], q["hap"])


class Checkpoint:
    """JSON lines, one per finished cluster; a config change makes a new file. The keys named in `heavy` (long row lists)
    are written to the file but NOT kept in memory: `stream()` reads them back one cluster at a time."""

    def __init__(self, folder, step, key_obj, heavy=()):
        os.makedirs(folder, exist_ok=True)
        k = hashlib.sha1(json.dumps(key_obj, sort_keys=True, default=str).encode()).hexdigest()[:10]
        self.path = os.path.join(folder, f"ckpt_{step}_{k}.jsonl")
        self.heavy = tuple(heavy)
        self.done = {}
        for r in self.stream():
            self.done[r["cluster_id"]] = {a: b for a, b in r.items() if a not in self.heavy}
        self.fh = open(self.path, "a", encoding="utf-8", newline="")

    def stream(self):
        """full records, the first complete line of each cluster"""
        if not os.path.exists(self.path):
            return
        seen = set()
        with open(self.path, encoding="utf-8") as fh:
            for line in fh:
                try:
                    r = json.loads(line)
                except ValueError:
                    continue                    # a line cut by a stop: the cluster is redone
                if r["cluster_id"] in seen:
                    continue
                seen.add(r["cluster_id"])
                yield r

    def add(self, rec):
        self.fh.write(json.dumps(rec, default=_js) + chr(10))
        self.fh.flush()
        self.done[rec["cluster_id"]] = {a: b for a, b in rec.items() if a not in self.heavy}

    def close(self):
        self.fh.close()


def _js(o):
    if isinstance(o, (np.integer,)):
        return int(o)
    if isinstance(o, (np.floating,)):
        return float(o)
    if isinstance(o, (np.bool_,)):
        return bool(o)
    return str(o)


def load_sd_pairs(path=None):
    """-> {chrom: [(start0, end, start0, end, pair_id)]}, 0-based half-open, pairs with both ends on one chromosome.
    L104 CHANGE (2026-12-02), two layouts read by their header:
      SD output set of lane L95 (sd_pairs.tsv; columns A_chromosome / A_start / A_end / B_...; 1-based CLOSED as its header and
        its SPEC state): start0 = start - 1.
      pair table of lane L04 (D09_SD_pairs_with_group; columns chrom / start / end / target / tstart / tend; 0-based HALF-OPEN):
        start0 = start. Lane L21 (0.2.1) subtracted 1 here: every start was 1 bp too far left; fixed in this copy only."""
    path = path or SD_PAIRS
    out = {}
    if not os.path.exists(path):
        return None
    d = read_tsv(path)
    if "A_chromosome" in d.columns:
        d = d[d["A_chromosome"] == d["B_chromosome"]]
        for ch, s, e, ts, te, pid in zip(d["A_chromosome"], d["A_start"], d["A_end"], d["B_start"], d["B_end"], d["pair_id"]):
            out.setdefault(ch, []).append((int(s) - 1, int(e), int(ts) - 1, int(te), pid))
        return out
    d = d[d["chrom"] == d["target"]]
    for ch, s, e, ts, te, pid in zip(d["chrom"], d["start"], d["end"], d["tstart"], d["tend"], d["SD_pair_ID"]):
        out.setdefault(ch, []).append((int(s), int(e), int(ts), int(te), pid))
    return out


def load_l08_states(paths=L08_COPIES):
    out = {}
    for p in paths:
        if not os.path.exists(p):
            continue
        d = read_tsv(p, usecols=["hap", "gene_id", "copy_class", "reasons"])
        d = d[d["gene_id"].notna()]
        for h, g, r in zip(d["hap"], d["gene_id"], d["reasons"]):
            out[f"{h}|{g}"] = A.integrity_state(r)
    return out


# ------------------------------------------------------------------------------------------------ the runner
class Additions:
    def __init__(self, run_dir, out_dir, big_dir, log=print, min_free_mb=300, te_dir=TE_DIR, te_bed=None, limit=None):
        self.R = RunData(run_dir, log)
        self.out = os.path.join(out_dir, self.R.name)
        self.big = os.path.join(big_dir, self.R.name)
        os.makedirs(self.out, exist_ok=True)
        os.makedirs(self.big, exist_ok=True)
        self.log, self.min_free, self.limit = log, min_free_mb, limit
        self.te_dir, self.te_bed = te_dir, te_bed
        self.key = dict(run=self.R.label, add=A.ADD, fix=X.FIX, version=A.VERSION)
        self.cat = X.Catalogue.read(W34_COPIES) if os.path.exists(W34_COPIES) else None
        # L104 CHANGE (2026-12-02): a run on the clusters of a FAMILY UNIT (family_id = TRIM / CTL, not a catalogue label) names the
        # catalogue family units (R1) of the unit's labels in <run folder>\family_unit_map.json {family_id: [labels]}; an intervening
        # gene that carries one of these labels is then classed 'same_family_unit', never 'other_family_unit'.
        fm = os.path.join(run_dir, "family_unit_map.json")
        if self.cat is not None and os.path.exists(fm):
            with open(fm, encoding="utf-8") as fh:
                for fam, labs in json.load(fh).items():
                    u = set()
                    for l in labs:
                        u |= self.cat.unit_of_label.get(l) or {l}
                    self.cat.unit_of_label[fam] = u | set(labs)
            self.key = dict(self.key, family_unit_map=hashlib.sha1(open(fm, "rb").read()).hexdigest()[:10], sd=SD_PAIRS)

    def p(self, name):
        return os.path.join(self.out, name)

    def guard(self):
        """memory rule (coordinator, 1 Dec): no work under `min_free_mb` (500) free. Free memory on the shared machine swings
        by several hundred MB within seconds, so the process first PAUSES (no work, polling every 5 s, up to 90 s); if the
        memory is still short it EXITS with the checkpoint written, and the wrapper restarts it when 600 MB are free."""
        f = free_mb()
        if f != f or f >= self.min_free:
            return
        t0 = time.time()
        while time.time() - t0 < 90:
            time.sleep(5)
            f = free_mb()
            if f >= self.min_free:
                self.n_pauses = getattr(self, "n_pauses", 0) + 1
                self.s_paused = getattr(self, "s_paused", 0.0) + time.time() - t0
                return
        raise LowMemory(f"free memory {f:.0f} MB < {self.min_free} MB for 90 s: stopped; rerun the same command to resume from the checkpoint")

    def todo(self):
        """the clusters counted once, plus the named clusters that are a second family label of a locus (their own member set is
        measured for the named-locus tables; they carry counted_once = False and enter no count, test or model)"""
        ids = self.R.ids(3)
        if self.limit:
            return ids[:self.limit]
        have = set(ids)
        return ids + [n["cluster_id"] for n in self.named_clusters() if n["cluster_id"] and n["cluster_id"] not in have]

    # ---------------------------------------------------------------- step path
    def step_path(self):
        R = self.R
        ck = Checkpoint(self.big, "path", dict(self.key, te=self.te_bed or self.te_dir), heavy=("te_units",))
        te = TEHits(self.te_dir, self.te_bed)
        sd = load_sd_pairs()
        l08 = load_l08_states()
        ids = self.todo()
        # chromosome order: one TE chromosome in memory at a time; inside, by family (one pair-store file at a time)
        ids.sort(key=lambda c: (R.qc.loc[c, "hap"], str(R.ext.loc[c, "chrom"]), R.qc.loc[c, "family_id"], c))
        t0 = time.time()
        n_new = 0
        for k, c in enumerate(ids, 1):
            if c in ck.done:
                continue
            self.guard()
            us = R.units[c]
            q = R.qc.loc[c]
            hap, chrom = q["hap"], us[0]["chrom"]
            rng = random.Random(f'{A.ADD["seed"]}|{c}|path')
            f, seg = A.path_additions(us, R.labels.get(c, {}), R.sim(c), rng, A.ADD, R.display)
            lo, hi = min(u["start0"] for u in us), max(u["end"] for u in us)
            rec = dict(cluster_id=c, features=f, segments=seg, te_units=[], sd_blocks=[], sd_pairs=[], intervening=[])
            f.update(X.spacing_structure(us, rng, X.FIX))
            f.update(X.strand_runs(us))
            dd = A.step_distances(members(us))
            f["log10_step_sd"] = float(np.std([math.log10(v + 1.0) for v in dd])) if len(dd) >= 2 else float("nan")
            if self.cat is not None:
                cf, cg = X.classify_intervening(us, q["family_id"], hap, self.cat)
                f.update(cf)
                rec["intervening"] = cg
            if sd is not None:
                sf, sb, spr = X.sd_blocks_v2(us, sd.get(chrom, []))
                f.update(sf)
                rec["sd_blocks"], rec["sd_pairs"] = sb, spr
            st = {u["gene_id"]: l08.get(f'{hap}|{u["gene_id"]}') for u in members(us)}
            f.update(A.integrity(us, st))
            f["te_annotation"] = ""
            if te.available(chrom):
                tf, tr = A.te_features(us, te.hits(chrom, lo, hi), te.chrom_share(chrom), A.ADD)
                f.update(tf)
                f["te_chrom_share"] = te.chrom_share(chrom)
                f["te_annotation"] = "joint library hits" if not self.te_bed else os.path.basename(self.te_bed)
                rec["te_units"] = tr
            ck.add(rec)
            n_new += 1
            if n_new % 50 == 0:
                self.log(f"  path {k}/{len(ids)} clusters; {time.time() - t0:.0f} s; free {free_mb():.0f} MB")
        ck.close()
        self.log(f"  path: {n_new} new clusters in {time.time() - t0:.0f} s ({len(ids)} in all)")
        # ---- tables
        rows, segs, sdb, sdp, ivg = [], [], [], [], []
        tep = os.path.join(self.big, "cluster_te_units.tsv")
        with open(tep + ".part", "w", encoding="utf-8", newline="\n") as fh:
            for h in R.head("A5: unit kind te_insertion: one row per TE hit (>= 100 bp) inside a cluster span, with its context; start0 0-based, end exclusive; TEs are annotated, never masked",
                            "TE coordinates: joint-library RepeatMasker hits made on assembly v1.0 = v1.0.2 coordinates (v1.0.2 only replaces Gar LG15 1,806,486-4,039,272 and Mac LG15 26,034,390-26,947,880 by N)"):
                fh.write("# " + h + "\n")
            fh.write("cluster_id\tunit_kind\tstart0\tend\tlength_bp\tte_entry\tdivergence_pct\tcontext\twhere\n")
            for c in ids:
                r = ck.done[c]
                rows.append(dict(R.meta(c), **r["features"]))
                segs += [dict(cluster_id=c, **s) for s in r["segments"]]
                sdb += [dict(cluster_id=c, **s) for s in r["sd_blocks"]]
                sdp += [dict(cluster_id=c, **s) for s in r.get("sd_pairs", [])]
                ivg += [dict(cluster_id=c, family_id=R.qc.loc[c, "family_id"], hap=R.qc.loc[c, "hap"], **s) for s in r.get("intervening", [])]
            want = set(ids)
            for r in ck.stream():
                c = r["cluster_id"]
                if c not in want:
                    continue
                for t in r["te_units"]:
                    fh.write(f'{c}\t{t["unit_kind"]}\t{t["start0"]}\t{t["end"]}\t{t["length_bp"]}\t{t["te_entry"]}\t{t["divergence_pct"]:.4g}\t{t["context"]}\t{t["where"]}\n')
        replace(tep + ".part", tep)
        # ---- U01: calls over all clusters (BH); U02: power at the observed spacing variability, then the state of every cluster
        X.structure_calls(rows, X.FIX)
        sdv = [r["log10_step_sd"] for r in rows if r.get("structure_tested") and r["log10_step_sd"] == r["log10_step_sd"]]
        noise = float(np.median(sdv)) if sdv else float("nan")
        pw = X.gradient_power(noise, X.FIX, A.ADD) if noise == noise else []
        nmin = X.min_testable_size(pw, 10.0, X.FIX["power"]["target"])
        for r in rows:
            if not r.get("spacing_trend_tested"):
                r["spacing_trend_state"], r["spacing_trend_supported_testable"] = "not tested (fewer than 6 steps)", ""
            elif nmin is None or r["n_members"] < nmin:
                r["spacing_trend_state"], r["spacing_trend_supported_testable"] = "not testable at this size", ""
            else:
                r["spacing_trend_state"] = "supported" if r["spacing_trend_supported"] else "not supported at a testable size"
                r["spacing_trend_supported_testable"] = bool(r["spacing_trend_supported"])
        write_tsv(self.p("gradient_power_table.tsv"), pw, None,
                  R.head("U02: power of the density-gradient test (A3) on PLANTED gradients at the observed spacing variability of this run: step distance grows by the fold from the first to the last step, "
                         f"log10-normal noise SD {noise:.3f} = median SD of log10(step distance + 1) over the tested clusters; {X.FIX['power']['reps']} synthetic loci per cell",
                         f"smallest size with power >= {X.FIX['power']['target']} for a tenfold gradient: {nmin if nmin else 'none up to 100 members'}; clusters below it are 'not testable at this size', never 'not detected'"))
        ls = [dict(cluster_id=r["cluster_id"], family_name=r["family_name"], hap=r["hap"], chrom=r["chrom"], n_members=r["n_members"], spacing_structure=r["spacing_structure"],
                   boundary_step=r["boundary_step"], boundary_step_bp=r["boundary_step_bp"], boundary_is_largest_step=r["boundary_is_largest_step"],
                   boundary_over_second_largest=r["boundary_over_second_largest"], members_left=r["boundary_members_left"], members_right=r["boundary_members_right"],
                   other_genes_in_step=r["boundary_other_genes"], pseudogene_records_in_step=r["boundary_pseudogene_records"], labels_of_other_genes_in_step=r["boundary_other_gene_labels"],
                   contrast_log10=r["boundary_contrast"], p_position_null=r["p_position_null"], q_position_null=r["q_position_null"],
                   p_step_shuffle_null=r["p_step_shuffle_null"], q_step_shuffle_null=r["q_step_shuffle_null"]) for r in rows if r.get("structure_tested")]
        write_tsv(self.p("cluster_spacing_boundaries.tsv"), ls, None,
                  R.head("U01: the best boundary step of every tested cluster (>= 6 members, >= 3 on each side) under TWO nulls, 999 draws each (smallest possible P 0.001), Benjamini-Hochberg q over the tested clusters of the run",
                         "position null = the same genes at random non-overlapping positions in the span; step-shuffle null = the cluster's own step distances in random order (asks whether the POSITION of the long step is special)",
                         "spacing_structure: 'subarrays' = q <= 0.05 under BOTH nulls, ratio >= 5, no other gene in the boundary step; 'one long step' = q <= 0.05 under the position null and ratio >= 5 only: "
                         "one intergenic step much longer than its neighbours, a property of the 500-kb joining rule, NOT a subarray; side summary = median of >= 3 steps, else the larger step (never a median of two)"))
        write_tsv(self.p("cluster_intervening_genes.tsv"), ivg, ["cluster_id", "family_id", "hap", "step", "gene_id", "labels", "intervening_class"],
                  R.head("U03: every protein-coding gene between members, classed: own_label_elsewhere (a genome-wide member of the cluster's own label), same_family_unit (another label of the same family unit R1), "
                         "broad_label_only (only broad domain labels), other_family_unit, no_catalogue_label; headline counts use other_family_unit only",
                         f"family units and broad labels: {self.cat.source if self.cat else 'not available'} (copy table on catalogue membership M046; changes when the catalogue is rebuilt)"))
        write_tsv(self.p("cluster_intra_sd_pairs.tsv"), sdp, ["cluster_id", "pair_id", "pair_class", "offset_bp", "copy1_start0", "copy1_end", "copy2_start0", "copy2_end"],
                  R.head("U05: every SD pair with both copies inside one cluster span: 'self-offset' = the two copies overlap each other (the array aligned against itself, offset = candidate tandem unit length); 'separate copies' otherwise"))
        write_tsv(self.p("additions_features_path.tsv"), rows, None,
                  R.head("A1 A2 A3 A5 A9 A10 + integrity, one row per cluster counted once (>= 3 members); NaN = undefined (never 0); a test not done is empty",
                         "none of these features is in the 0.1.0 shape model (predeclared_in_shape_model = False)"))
        write_tsv(self.p("cluster_subarrays.tsv"), segs,
                  ["cluster_id", "segmentation", "cutoff_key", "segment", "first_member", "last_member", "first_member_order", "last_member_order", "n_members",
                   "start0", "end", "median_step_distance_bp", "dominant_class_display", "dominant_class_share", "boundary_before_gap_bp",
                   "boundary_before_contrast", "boundary_before_p"],
                  R.head("A2: segments of each cluster: 'spacing' = cut at steps larger than both sides beyond random gene positions (minimum 3 genes per segment; not tested below 6 genes); "
                         "'class path' = composition change points of the class path against the order null, per identity cut-off",
                         "dominant_class_display = most frequent sequence class of the segment at the display cut-off (colour only)"))
        write_tsv(self.p("cluster_intra_sd_blocks.tsv"), sdb, ["cluster_id", "block", "start0", "end", "length_bp", "n_members", "members", "pairs", "block_reading", "n_self_offset_pairs"],
                  R.head("A9: merged copies of SD pairs with BOTH copies inside one cluster span (" + SD_LABEL + "); overlay, not a discovery feature"))
        return rows

    # ---------------------------------------------------------------- step spacer
    def step_spacer(self):
        R = self.R
        c_ = A.ADD["spacer"]
        ck = Checkpoint(self.big, "spacer", dict(self.key, te=self.te_bed or self.te_dir), heavy=("pairs",))
        te = TEHits(self.te_dir, self.te_bed)
        fa = {h: Fasta(p) for h, p in FASTA.items() if os.path.exists(p)}
        ids = self.todo()
        ids.sort(key=lambda c: (R.qc.loc[c, "hap"], str(R.ext.loc[c, "chrom"]), R.qc.loc[c, "family_id"], c))
        t0 = time.time()
        n_new = n_pairs = n_ali = 0
        t_ali = 0.0
        for k, c in enumerate(ids, 1):
            if c in ck.done:
                continue
            self.guard()
            tc = time.time()
            us = R.units[c]
            mem = members(us)
            hap, chrom = R.qc.loc[c, "hap"], us[0]["chrom"]
            if hap not in fa or chrom not in fa[hap].fai or len(mem) < 2:
                ck.add(dict(cluster_id=c, features=dict(spacer_state="no sequence" if len(mem) >= 2 else "fewer than 2 members"), pairs=[], spacers=[]))
                continue
            lo, hi = mem[0]["start0"], mem[-1]["end"]
            seq = fa[hap].fetch(chrom, lo, hi)
            masked = None
            if te.available(chrom):
                b = bytearray(seq.encode())
                for s, e, _, _ in te.hits(chrom, lo, hi):
                    if e - s >= A.ADD["te"]["min_hit_bp"]:
                        a_, b_ = max(0, s - lo), min(len(b), e - lo)
                        if b_ > a_:
                            b[a_:b_] = b"N" * (b_ - a_)
                masked = b.decode()
            spacers, sp_info = [], []
            for i, (x, y) in enumerate(zip(mem, mem[1:])):
                s, e = x["end"], y["start0"]
                ln = e - s
                sq = seq[s - lo:e - lo] if ln > 0 else ""
                why = ("overlapping or abutting genes" if ln <= 0 else f"shorter than {c_['min_spacer_bp']} bp" if ln < c_["min_spacer_bp"]
                       else f"longer than {c_['max_spacer_bp']} bp" if ln > c_["max_spacer_bp"] else "holds N" if "N" in sq else "")
                sp_info.append(dict(step=i + 1, start0=s, end=e, length_bp=max(0, ln), used=not why, not_used_reason=why))
                if not why:
                    spacers.append(dict(idx=i, name=f"step{i + 1}", seq=sq, masked_seq=masked[s - lo:e - lo] if masked is not None else None))
            bodies = []
            for i, u in enumerate(mem):
                sq = seq[u["start0"] - lo:u["end"] - lo]
                if c_["min_spacer_bp"] <= len(sq) <= c_["max_gene_body_bp"] and "N" not in sq:
                    bodies.append(dict(idx=i, name=u["gene_id"], seq=sq))
            sp = X.spacer_matrix_v2(spacers, A.ADD)
            gb = X.spacer_matrix_v2(bodies, A.ADD)
            byi = {s["idx"]: s for s in spacers}
            for r in sp:
                if r["adjacent"] and c_["parasail_scope"] == "adjacent" and max(r["len_i"], r["len_j"]) <= c_["parasail_max_bp"] and not A.nan(r["c13"]):
                    if r["c13"] < c_["parasail_min_c13"]:
                        r["nt_identity"], r["nt_cover"], r["nt_strand"] = float("nan"), 0.0, "not aligned: shared 13-mers under the limit"
                        continue
                    ta = time.time()
                    r["nt_identity"], r["nt_cover"], r["nt_strand"] = A.nt_align(byi[r["i"]]["seq"], byi[r["j"]]["seq"], A.ADD)
                    t_ali += time.time() - ta
                    n_ali += 1
            f = A.spacer_features(sp, gb, mem, R.sim(c), A.ADD)
            f.update(X.spacer_features_v2(sp, gb))
            f.update(n_spacers=len(sp_info), n_spacers_used=len(spacers), n_gene_bodies_used=len(bodies), spacer_state="measured")
            for r in sp:
                r.update(element="spacer")
            for r in gb:
                r.update(element="gene_body")
            ck.add(dict(cluster_id=c, features=f, pairs=sp + gb, spacers=sp_info))
            n_new += 1
            if time.time() - tc > 30:
                self.log(f"   slow cluster {c}: {len(mem)} members, {len(spacers)} spacers used, {time.time() - tc:.0f} s; free {free_mb():.0f} MB")
            n_pairs += len(sp) + len(gb)
            if n_new % 25 == 0:
                self.log(f"  spacer {k}/{len(ids)} clusters; {n_pairs} pairs; {n_ali} alignments ({t_ali:.0f} s); {time.time() - t0:.0f} s; free {free_mb():.0f} MB")
        ck.close()
        self.log(f"  spacer: {n_new} new clusters, {n_pairs} pairs, {n_ali} alignments in {time.time() - t0:.0f} s")
        rows = []
        pp = os.path.join(self.big, "cluster_spacer_similarity.tsv")
        cols = ["cluster_id", "element", "i", "j", "name_i", "name_j", "len_i", "len_j", "adjacent", "c20", "j20", "shared_over_larger", "c20_lowcomplexity_removed", "c13", "c20_te_excluded", "nt_identity", "nt_cover",
                "nt_strand", "flank_protein_sim_mean", "flank_gene_body_c20_mean"]
        with open(pp + ".part", "w", encoding="utf-8", newline="\n") as fh:
            for h in R.head("WORDING: these columns say how far two sequences SHARE EXACT 20-mers; that is not a statement of homology (diverged homologous sequence shares none). j20 = Jaccard; shared_over_larger = shared / 20-mers of the larger element; "
                            f"c20_lowcomplexity_removed = c20 after removing 20-mers that equal themselves shifted by 1-{X.FIX['lowcomplexity_max_period']} bases (homopolymer to hexamer repeats)",
                            "A4: one row per pair of spacers (element = spacer; i, j = step number - 1) or of member gene bodies (element = gene_body; i, j = member order - 1) of one cluster",
                            "c20 / c13 = shared canonical 20-mers / 13-mers divided by the k-mers of the smaller element (exact k-mers, both strands; below about 90 % identity 20-mers are lost); "
                            "c20_te_excluded = the same after annotated TE bases were set to N; nt_identity / nt_cover = local alignment of NEIGHBOURING spacers <= 10 kb (match 2, mismatch -3, gap 5 / 2)",
                            "assembly v1.0.2; spacers > 50 kb, < 200 bp or holding N are not used (listed in cluster_spacers.tsv)"):
                fh.write("# " + h + "\n")
            fh.write("\t".join(cols) + "\n")
            for c in ids:
                rows.append(dict(cluster_id=c, **ck.done[c]["features"]))
            want = set(ids)
            for r in ck.stream():
                c = r["cluster_id"]
                if c not in want:
                    continue
                for x in r["pairs"]:
                    fh.write(c + "\t" + "\t".join(("%.5g" % x[k]) if isinstance(x.get(k), float) else str(x.get(k, "")) for k in cols[1:]) + "\n")
        replace(pp + ".part", pp)
        write_tsv(os.path.join(self.big, "cluster_spacers.tsv"), [dict(cluster_id=c, **s) for c in ids for s in ck.done[c]["spacers"]],
                  ["cluster_id", "step", "start0", "end", "length_bp", "used", "not_used_reason"], R.head("A4: every step of every cluster and why a spacer was not used"))
        write_tsv(self.p("additions_features_spacer.tsv"), rows, None, R.head("A4 features per cluster; NaN = undefined"))
        self.neg_spacer_pairs(ids, fa)
        return rows

    def neg_spacer_pairs(self, ids, fa):
        """NEG- reference of A4: k = 20 containment between spacers of clusters on DIFFERENT chromosomes of one haplotype"""
        R, c_ = self.R, A.ADD["spacer"]
        rng = random.Random(f'{A.ADD["seed"]}|negspacer')
        pool = []
        for c in ids:
            us = R.units[c]
            mem = members(us)
            hap, chrom = R.qc.loc[c, "hap"], us[0]["chrom"]
            cand = [(x["end"], y["start0"]) for x, y in zip(mem, mem[1:]) if c_["min_spacer_bp"] <= y["start0"] - x["end"] <= 20000]
            if cand and hap in fa:
                pool.append((c, hap, chrom) + rng.choice(cand))
        rng.shuffle(pool)
        pool = pool[:300]
        km = []
        for c, hap, chrom, s, e in pool:
            sq = fa[hap].fetch(chrom, s, e)
            km.append(None if "N" in sq else A.canon_kmers(A.encode(sq), c_["k_primary"]))
        vals = []
        tries = 0
        while len(vals) < c_["neg_random_pairs"] and tries < 20 * c_["neg_random_pairs"] and len(pool) > 3:
            tries += 1
            a, b = rng.randrange(len(pool)), rng.randrange(len(pool))
            if a == b or pool[a][1] != pool[b][1] or pool[a][2] == pool[b][2] or km[a] is None or km[b] is None:
                continue
            if len(km[a]) < c_["min_kmers"] or len(km[b]) < c_["min_kmers"]:
                continue
            vals.append(A.containment(km[a], km[b]))
        v = np.array(vals, dtype=float)
        row = dict(control="NEG- spacers of clusters on different chromosomes (same haplotype), k = 20 containment", n_spacers_in_pool=len(pool), n_pairs=len(vals))
        if len(v):
            row.update(median=float(np.median(v)), q95=float(np.percentile(v, 95)), q99=float(np.percentile(v, 99)), max=float(np.max(v)),
                       share_ge_0_1=float(np.mean(v >= 0.1)), share_ge_0_5=float(np.mean(v >= 0.5)))
        write_tsv(self.p("spacer_NEG_random_pairs.tsv"), [row], None, self.R.head("NEG- reference of A4 (chance + shared repeats between unrelated spacers <= 20 kb)"))
        return row

    # ---------------------------------------------------------------- step matrix (A8)
    def matrix_rows(self, c):
        R = self.R
        mem = members(R.units[c])
        q = R.qc.loc[c]
        st = R.store.get(q["family_id"])
        if st is None:
            return
        idx = st[0]
        ii = [idx.get(f'{q["hap"]}|{u["gene_id"]}') for u in mem]
        for a in range(len(mem)):
            for b in range(a + 1, len(mem)):
                if ii[a] is None or ii[b] is None:
                    yield (a + 1, b + 1, mem[a]["gene_id"], mem[b]["gene_id"], float("nan"), float("nan"), float("nan"))
                else:
                    yield (a + 1, b + 1, mem[a]["gene_id"], mem[b]["gene_id"], float(st[1][ii[a], ii[b]]), float(st[2][ii[a], ii[b]]), float(st[3][ii[a], ii[b]]))

    def step_matrix(self):
        R = self.R
        ids = self.todo()
        ids.sort(key=lambda c: (R.qc.loc[c, "family_id"], c))
        pp = os.path.join(self.big, "cluster_ordered_similarity_matrix.tsv")
        n = 0
        with open(pp + ".part", "w", encoding="utf-8", newline="\n") as fh:
            for h in R.head("A8: pairwise protein similarity of the member genes of each cluster, members in genomic order (i, j = member order, i < j; the matrix is symmetric, diagonal = 1)",
                            "similarity = identical positions / longer protein; identity = identical / alignment columns; coverage = alignment columns / longer protein (pair store of the run; empty = no protein)"):
                fh.write("# " + h + "\n")
            fh.write("cluster_id\ti\tj\tgene_i\tgene_j\tsimilarity\tidentity\tcoverage\n")
            for c in ids:
                for r in self.matrix_rows(c):
                    fh.write(c + "\t%d\t%d\t%s\t%s\t" % r[:4] + "\t".join("" if x != x else "%.4f" % x for x in r[4:]) + "\n")
                    n += 1
        replace(pp + ".part", pp)
        self.log(f"  matrix: {n} pair rows of {len(ids)} clusters -> {pp}")
        return n

    # ---------------------------------------------------------------- flags
    def feature_table(self):
        """one row per cluster: 0.1.0 raw features + statements + additions (whatever part tables exist)"""
        R = self.R
        f = R.feat.set_index("cluster_id")
        st = read_tsv(os.path.join(R.dir, "cluster_path_statements.tsv"), dtype={"cutoff_key": str})
        mc = st.groupby("cluster_id")["module_called"].apply(lambda x: bool((x.astype(str) == "True").any()))
        sd_ = st[st.cutoff_key == R.display].set_index("cluster_id")
        rows = {}
        once = set(R.ids(3))
        for c in self.todo():
            r = R.meta(c)
            r["counted_once"] = c in once
            r["in_shape_model"] = str(f.loc[c, "in_shape_model"]) == "True"
            for n in F.F_NAMES:
                r["raw__" + n] = fnum(f.loc[c, "raw__" + n]) if ("raw__" + n) in f.columns else float("nan")
            lab = R.labels.get(c, {}).get(R.display, {})
            cnt = {}
            for u in members(R.units[c]):
                l = lab.get(u["gene_id"])
                if l:
                    cnt[l] = cnt.get(l, 0) + 1
            r["n_classes_ge2_copies_display"] = sum(1 for v in cnt.values() if v >= 2)
            r["n_classes_display"] = len(cnt)
            r["module_called_any_cutoff"] = bool(mc.get(c, False))
            if c in sd_.index:
                r["orient_supported_display"] = str(sd_.loc[c, "orient_supported"]) == "True"
                r["spacing_regular_display"] = str(sd_.loc[c, "spacing_regular"]) == "True"
                r["run_supported_display"] = str(sd_.loc[c, "run_supported"]) == "True"
            else:
                r["orient_supported_display"] = r["spacing_regular_display"] = r["run_supported_display"] = False
            r["members_overlapping_sd_fraction"] = fnum(R.ext.loc[c, "members_overlapping_sd_fraction"]) if c in R.ext.index else float("nan")
            rows[c] = r
        for part in ("additions_features_path.tsv", "additions_features_spacer.tsv"):
            d = read_tsv_or_none(self.p(part)) if os.path.exists(self.p(part)) else None
            if d is not None:
                for rec in d.to_dict("records"):
                    c = rec["cluster_id"]
                    if c in rows:
                        for k, v in rec.items():
                            if k not in rows[c]:
                                rows[c][k] = v
        return rows

    def step_flags(self):
        R = self.R
        tab = self.feature_table()
        out = []
        for c, r in tab.items():
            fl = A.evaluate_flags(r)
            row = dict(r)
            for k, v in fl.items():
                row[k] = "" if v is None else bool(v)
            row["n_flags_set2"] = sum(1 for k in ("P1_homogeneous_tandem", "P2_multi_variant_tandem", "P3_composite_periodic", "P4_mixed_orientation", "P5_interrupted",
                                                  "P6_internally_partitioned") if fl[k])
            row["n_flags_set1"] = sum(1 for k in ("S1_regular", "S2_compartmentalized", "S3_density_gradient", "S4_sequence_partitioned",
                                                  "S5_recurrent_composite_blocks", "S6_nested") if fl[k])
            out.append(row)
        df = pd.DataFrame(out)
        lead = ["cluster_id", "counted_once", "family_id", "family_name", "hap", "chrom", "start", "end", "n_members", "in_shape_model"] + A.FLAG_NAMES + ["n_flags_set2", "n_flags_set1"]
        rules = ["FLAG RULES (PROPOSALS; descriptive flags, not mutually exclusive, never classes): " + " || ".join(
            f"{n} [{lst}] = " + " AND ".join(f"{c} {op} {'' if v is None else v}".strip() for c, op, v in conds) + f" ({note})" for n, lst, _, conds, note in A.FLAG_RULES)]
        write_tsv(self.p("cluster_pattern_flags.tsv"), df, lead,
                  R.head("one row per cluster counted once (>= 3 members); a flag is True / False / empty (= not evaluable: a needed value is undefined, e.g. not tested below 6 genes)", *rules))
        # ---- counts and overlaps (clusters counted once only; named second-label clusters stay in the flag table with counted_once False)
        df = df[df.counted_once].copy()
        cnt, ov = [], []
        for sub, mn in (("minimum 3", 3), ("minimum 5", 5)):
            d = df[df.n_members >= mn]
            for hap in R.haps:
                h = d[d.hap == hap]
                for n, lst, text, _, note in A.FLAG_RULES:
                    t = int((h[n] == True).sum())            # noqa: E712
                    ev = int((h[n] != "").sum())
                    cnt.append(dict(subset=sub, hap=hap, flag=n, list=lst, definition=text, n_clusters=len(h), n_evaluable=ev, n_true=t,
                                    share_of_evaluable=t / ev if ev else float("nan"), share_of_all=t / len(h) if len(h) else float("nan"), rule_note=note))
                for lab, col in (("set 2 (P1-P6)", "n_flags_set2"), ("set 1 (S1-S6)", "n_flags_set1")):
                    for k, name in ((0, "none"), (1, "exactly one"), (2, "two or more")):
                        t = int((h[col] == k).sum()) if k < 2 else int((h[col] >= 2).sum())
                        cnt.append(dict(subset=sub, hap=hap, flag=f"number of flags of {lab}: {name}", list=lab, n_clusters=len(h), n_evaluable=len(h), n_true=t,
                                        share_of_all=t / len(h) if len(h) else float("nan")))
                for a in A.FLAG_NAMES:
                    for b in A.FLAG_NAMES:
                        ov.append(dict(subset=sub, hap=hap, flag_row=a, flag_col=b, n_both=int(((h[a] == True) & (h[b] == True)).sum())))   # noqa: E712
        write_tsv(self.p("pattern_flag_counts.tsv"), cnt, None, R.head("flag counts per haplotype and minimum size; called / evaluable / all clusters", *rules))
        write_tsv(self.p("pattern_flag_overlap_long.tsv"), ov, None, R.head("clusters with both flags (diagonal = flag total), long format"))
        # ---- family profiles and Gar-Mac agreement
        prim = [n for n, lst, *_ in A.FLAG_RULES if "proxy" not in lst and n not in ("S2_compartmentalized", "S5_recurrent_composite_blocks")]
        prof = []
        for (fam, name), g in df.groupby(["family_id", "family_name"], dropna=False):
            rec = dict(family_id=fam, family_name=name)
            for hap in R.haps:
                h = g[g.hap == hap]
                rec[f"n_clusters_{hap}"] = len(h)
                rec[f"n_members_in_clusters_{hap}"] = int(h.n_members.sum())
                for n in prim:
                    ev = (h[n] != "").sum()
                    rec[f"{n}__{hap}_true"] = int((h[n] == True).sum())          # noqa: E712
                    rec[f"{n}__{hap}_share"] = float((h[n] == True).sum() / ev) if ev else float("nan")   # noqa: E712
            ha, hb = R.haps[0], R.haps[-1]
            if len(R.haps) == 2 and rec[f"n_clusters_{ha}"] and rec[f"n_clusters_{hb}"]:
                dif = [abs(rec[f"{n}__{ha}_share"] - rec[f"{n}__{hb}_share"]) for n in prim
                       if not (math.isnan(rec[f"{n}__{ha}_share"]) or math.isnan(rec[f"{n}__{hb}_share"]))]
                rec["profile_abs_difference_mean"] = float(np.mean(dif)) if dif else float("nan")
                rec["n_flags_compared"] = len(dif)
            prof.append(rec)
        write_tsv(self.p("family_flag_profiles.tsv"), prof, None,
                  R.head("per catalogue family and haplotype: clusters with each flag / evaluable clusters; profile_abs_difference_mean = mean over the flags of |share Gar - share Mac| (0 = same profile)",
                         "flags compared: " + ", ".join(prim)))
        self._pair_agreement(df, prim)
        return df

    def _pair_agreement(self, df, prim):
        """flag agreement inside homologous cluster pairs (one pair per family: the largest), against re-paired clusters"""
        R = self.R
        hp = read_tsv(os.path.join(R.dir, "homologous_cluster_architecture_comparison.tsv"), usecols=["pair_id", "cluster_a", "cluster_b", "n_a", "n_b"]).drop_duplicates("pair_id")
        d = df.set_index("cluster_id")
        hp = hp[hp.cluster_a.isin(d.index) & hp.cluster_b.isin(d.index)].copy()
        hp["fam"] = [d.loc[c, "family_id"] for c in hp.cluster_a]
        hp["size"] = hp.n_a + hp.n_b
        one = hp.sort_values("size", ascending=False).drop_duplicates("fam")
        rng = np.random.default_rng(A.ADD["seed"])
        rows = []
        for n in prim:
            a = [d.loc[c, n] for c in one.cluster_a]
            b = [d.loc[c, n] for c in one.cluster_b]
            ok = [(x, y) for x, y in zip(a, b) if x != "" and y != ""]
            rec = dict(flag=n, n_pairs=len(one), n_pairs_evaluable=len(ok))
            if len(ok) < 8:
                rec["state"] = "not tested: fewer than 8 evaluable pairs"
                rows.append(rec)
                continue
            x = np.array([bool(p[0]) for p in ok])
            y = np.array([bool(p[1]) for p in ok])
            conc = float((x == y).mean())
            okm = np.array([p != "" and q_ != "" for p, q_ in zip(a, b)])
            st_ = X.size_classes(one.n_a.values[okm], one.n_b.values[okm], X.FIX["agreement"]["size_classes"])
            res = X.stratified_agreement(x, y, st_, rng, X.FIX["agreement"]["n_perm"])
            rec.update(state="tested", both=int((x & y).sum()), only_cluster_a=int((x & ~y).sum()), only_cluster_b=int((~x & y).sum()), neither=int((~x & ~y).sum()),
                       jaccard_of_true=float((x & y).sum() / max(1, (x | y).sum())), **res)
            rows.append(rec)
        nt = sum(1 for r in rows if r.get("state") == "tested")
        for r in rows:
            if r.get("state") == "tested":
                r["passes_bonferroni_size_stratified"] = bool(r["p_size_stratified"] <= 0.05 / nt)
                r["passes_bonferroni_free_repairing"] = bool(r["p_free_repairing"] <= 0.05 / nt)
        write_tsv(self.p("homologous_pair_flag_agreement.tsv"), rows, None,
                  R.head("Gar-Mac agreement of each flag inside homologous cluster pairs (correspondence table of the run; one pair per family = the largest), against the same clusters re-paired (NEG-, 1,999 draws, smallest possible P 0.0005): (a) freely, (b) only WITHIN size classes (quartiles of log members of both sides; U06: several flags depend on cluster size). The mark of record is the size-stratified one; re-pairing within a family is not possible (one pair per family); cluster_a / cluster_b as in the correspondence table of the run (project: a = Gar, b = Mac)",
                         f"{nt} flags tested: Bonferroni alpha = 0.05 / {max(1, nt)} = {0.05 / max(1, nt):.4f}; a flag that is rare or nearly universal cannot differ from re-pairing"))
        return rows

    # ---------------------------------------------------------------- model helpers
    def model(self, min_members=5):
        """the primary design of the run rebuilt from the features table (check: equals the z__ columns)"""
        R = self.R
        f = R.feat.set_index("cluster_id")
        table = {c: {n: fnum(f.loc[c, "raw__" + n]) for n in F.F_NAMES if ("raw__" + n) in f.columns} for c in f.index}
        elig = [c for c in R.ids(min_members)]
        des = SH.design(table, elig, R.cfg)
        return table, des

    # ---------------------------------------------------------------- A6
    def step_family(self):
        R = self.R
        res_rows, fam_rows = [], []
        plan = "A6 plan written before the run: 2 minimum sizes x 2 haplotypes x 2 scopes = 8 tests per run; 499 label permutations, smallest P 0.002; Bonferroni alpha 0.05 / 8 = 0.00625"
        for mn in (5, 3):
            table, des = self.model(mn)
            ids = des["ids"]
            X = des["X"]
            fam = [R.qc.loc[c, "family_id"] for c in ids]
            hap = np.array([R.qc.loc[c, "hap"] for c in ids])
            chrom = np.array([str(R.ext.loc[c, "chrom"]) for c in ids])
            for hi_, h in enumerate(R.haps):
                m = hap == h
                for dc in (False, True):
                    rng = np.random.default_rng([A.ADD["seed"], mn, int(dc), hi_])
                    res, rows = A.family_similarity_test(X[m], [f for f, k in zip(fam, m) if k], chrom[m], rng, A.ADD["family_test"]["n_perm"], different_chromosome=dc)
                    scope = "pairs on different chromosomes only" if dc else "all cluster pairs of a family"
                    res_rows.append(dict(model=f"minimum {mn} member genes", hap=h, scope=scope, n_model_features=X.shape[1], **res))
                    fam_rows += [dict(model=f"minimum {mn} member genes", hap=h, scope=scope, family_name=self._famname(r["family_id"]), **r) for r in rows]
        write_tsv(self.p("family_architecture_similarity_test.tsv"), res_rows, None,
                  R.head("A6 (chat test 2): are independent clusters of one family more alike in fingerprint than clusters of different families? distance = Euclidean on the group-weighted robust-scaled model features of the run",
                         "statistic = median over families of the mean distance between the family's clusters; NEG- = family labels permuted among the clusters of the haplotype; lower than NEG- = more alike", plan,
                         "limits: two catalogue labels of one biological family count as different families (conservative); clusters of one family on one chromosome can be pieces of one array (see the different-chromosome scope)"))
        write_tsv(self.p("family_architecture_similarity_per_family.tsv"), fam_rows, None,
                  R.head("A6 per family (descriptive; the share is NOT a per-family test: about 100 families at a resolution of 1 / 500 are not resolvable after correction)"))
        return res_rows

    def _famname(self, fid):
        x = self.R.ext[self.R.ext.family_id == fid]
        return x.family_name.iloc[0] if len(x) else ""

    # ---------------------------------------------------------------- A7
    def step_damage(self, max_seconds=1500):
        R = self.R
        dc = A.ADD["damage_real"]
        table, des = self.model(5)
        ids, names = des["ids"], des["names"]
        sc = {r["feature"]: (r["center"], r["scale"]) for r in des["log"] if r["decision"] == "kept" and "center" in r}
        w = des["weights"]
        pc = SH.pca(des["X"])
        mu = des["X"].mean(axis=0)
        L = pc["loadings"][:2]
        sd = pc["scores"][:, :2].std(axis=0)
        Zl = SH.ward(des["X"])
        ks = [k for k in R.cfg["ward_k"] if k < len(ids) // 2]
        ref = {k: SH.cut(Zl, k) for k in ks}
        clip = R.cfg["scale_clip"]

        def vec(c, units):
            v, _ = F.fingerprint(units, {k: R.labels.get(c, {}).get(k, {}) for k in R.grid}, R.sim(c), R.cfg, random.Random(0))
            x = []
            for n in names:
                t = F.transform(n, v[n])
                if math.isnan(t):
                    return None, v
                x.append(float(np.clip((t - sc[n][0]) / sc[n][1], -clip, clip)))
            return np.array(x) * w, v
        # ---- level 0: the recomputation reproduces the run (regression of the reader + the pair store)
        t0 = time.time()
        worst, nbad, tm = 0.0, 0, []
        base = {}
        for i, c in enumerate(ids):
            ta = time.time()
            x, v = vec(c, R.units[c])
            tm.append(time.time() - ta)
            base[c] = x
            if x is None:
                nbad += 1
                continue
            worst = max(worst, float(np.max(np.abs(x - des["X"][i]))))
        per = float(np.mean(tm))
        self.log(f"  damage: level 0 on {len(ids)} loci: {time.time() - t0:.0f} s ({per * 1000:.0f} ms per locus); largest |recomputed - run| scaled feature value {worst:.2e}; undefined {nbad}")
        nmem = {c: len(members(R.units[c])) for c in ids}
        levels = [("one member removed", None)] if dc["one_member_level"] else []
        levels += [(f"{int(p * 100)} % of the members removed", p) for p in dc["levels"]]
        work = sum(sum(1 for c in ids if (1 if p is None else round(p * nmem[c])) >= 1) for _, p in levels)
        draws = dc["draws"]
        proj = work * draws * per
        if proj > max_seconds:
            draws = max(5, int(max_seconds / (work * per)))
        self.log(f"  damage: projected {work} recomputations per draw x {dc['draws']} draws x {per * 1000:.0f} ms = {proj:.0f} s; draws used {draws} (budget {max_seconds} s)")
        from sklearn.metrics import adjusted_rand_score
        from scipy.cluster.hierarchy import fcluster
        rows = [dict(level="0 (nothing removed)", fraction=0.0, statistic="largest |recomputed - run| scaled feature value (regression of the recomputation)", value=worst,
                     n_loci=len(ids), n_draws=1, note="NEG- reference: must be about 0")]
        # one checkpoint per level (a level is 3-8 minutes on the busy machine): a stop loses at most the level in work
        ckp = os.path.join(self.big, "ckpt_damage_" + hashlib.sha1(json.dumps(dict(self.key, draws=draws), sort_keys=True, default=str).encode()).hexdigest()[:10] + ".json")
        done_levels = {}
        if os.path.exists(ckp):
            with open(ckp, encoding="utf-8") as fh:
                done_levels = json.load(fh)
        for lname, p in levels:
            if lname in done_levels:
                rows += done_levels[lname]
                self.log(f"  damage: {lname}: read from the checkpoint")
                continue
            n0 = len(rows)
            rng = random.Random(f'{A.ADD["seed"]}|damage|{lname}')
            sh1, sh2, aris, nchg, nout = [], [], {k: [] for k in ks}, [], []
            for d in range(draws):
                self.guard()
                Xd = np.array(des["X"], copy=True)
                keep = np.ones(len(ids), bool)
                chg = 0
                for i, c in enumerate(ids):
                    k = 1 if p is None else int(round(p * nmem[c]))
                    if k < 1:
                        continue
                    us = R.units[c]
                    mi = [j for j, u in enumerate(us) if u["is_core"]]
                    drop = set(rng.sample(mi, k))
                    x, _ = vec(c, [u for j, u in enumerate(us) if j not in drop])
                    chg += 1
                    if x is None:
                        keep[i] = False
                        continue
                    Xd[i] = x
                    dz = (x - des["X"][i]) @ L.T / sd
                    sh1.append(abs(float(dz[0])))
                    sh2.append(abs(float(dz[1])))
                nchg.append(chg)
                nout.append(int((~keep).sum()))
                if keep.sum() > 2 * max(ks):
                    Zd = SH.ward(Xd[keep])
                    for k in ks:
                        aris[k].append(float(adjusted_rand_score(ref[k][keep], fcluster(Zd, k, criterion="maxclust"))))
            for ax, v in (("axis 1", sh1), ("axis 2", sh2)):
                q = qs(v)
                rows.append(dict(level=lname, fraction=p if p is not None else float("nan"), statistic=f"|shift| of the {ax} score of a damaged locus, in SD of the axis over all loci",
                                 value=q[0], q25=q[1], q75=q[2], q95=q[3],
                                 n_loci=int(np.median(nchg)), n_draws=draws, note=f"loci with >= 1 member removed per draw (median); undefined after removal {int(np.median(nout))}"))
            for k in ks:
                q = qs(aris[k])
                rows.append(dict(level=lname, fraction=p if p is not None else float("nan"), statistic=f"adjusted Rand index of the Ward cut k = {k} vs the full fit (all loci, damaged ones replaced)",
                                 value=q[0], q25=q[1], q75=q[2], q95=q[3],
                                 n_loci=len(ids), n_draws=draws, note="candidate cuts of a continuum (L21 verdict): a low index is expected and is not a loss of a class"))
            self.log(f"  damage: {lname}: axis-1 shift median {qs(sh1)[0]:.3f} SD; {time.time() - t0:.0f} s")
            done_levels[lname] = rows[n0:]
            with open(ckp + ".part", "w", encoding="utf-8") as fh:
                json.dump(done_levels, fh, default=_js)
            replace(ckp + ".part", ckp)
        write_tsv(self.p("fingerprint_damage_real_loci.tsv"), rows, ["level", "fraction", "statistic", "value", "q25", "q75", "q95", "n_loci", "n_draws", "note"],
                  R.head("A7 (chat test 5): member genes removed at random from the real loci of the primary model (minimum 5), fingerprint recomputed (no permutation statements: none of the model features needs one), "
                         "scaled with the full-fit centres and scales, projected on the full-fit axes; number removed = round(fraction x members), so small loci change only at the higher levels; 'one member removed' changes every locus",
                         f"draws per level: {draws} (brief: 30; reduced only if the projected time passes the statistical-step budget); the removed gene is taken out of the path (it does not become an intervening gene)"))
        return rows

    # ---------------------------------------------------------------- sensitivity: the model with the added features
    def step_sens(self):
        R = self.R
        tab = self.feature_table()
        f = R.feat.set_index("cluster_id")
        cand = [n for n in ("steps_with_other_family_fraction", "other_family_gene_share", "largest_subarray_share", "spacing_cp_contrast", "spacing_trend_abs_rho",
                            "identity_bp_distance_rho", "spacer_sim_median", "gene_body_sim_median", "spacer_minus_genebody_kmer_sim", "te_bp_share_of_spacers",
                            "members_in_intra_cluster_sd_blocks_share") if any(n in r for r in tab.values())]
        table = {}
        for c in f.index:
            table[c] = {n: fnum(f.loc[c, "raw__" + n]) for n in F.F_NAMES if ("raw__" + n) in f.columns}
            for n in cand:
                table[c][n] = fnum(tab.get(c, {}).get(n, float("nan")))
        fam = {c: R.qc.loc[c, "family_id"] for c in f.index}
        rows = []
        asg = []
        tr = R.cfg["types_rule"]

        def summarise(tag, fit, added):
            if "ward" not in fit:
                rows.append(dict(model=tag, statistic="not fitted", note=fit.get("verdict", "")))
                return
            if 2 in fit["ward"]:
                best = None
                for nm in fit["design"]["names"]:
                    col = nm if nm in added else "raw__" + nm
                    t_, a_, j_, n_ = X.single_threshold([fnum(tab.get(c, {}).get(col, float("nan"))) for c in fit["design"]["ids"]], fit["ward"][2])
                    if a_ == a_ and (best is None or a_ > best[1]):
                        best = (nm, a_, j_, t_, n_)
                if best:
                    rows.append(dict(model=tag, statistic="U09: the single model feature whose ONE threshold reproduces the two-group cut best",
                                     note=f"{best[0]} at threshold {best[3]:.3f}: {best[1]:.3f} of {best[4]} loci on the same side; Jaccard of the smaller group {best[2]:.2f}"))
                thr, acc, jac, nn = X.single_threshold([fnum(tab.get(c, {}).get("gene_body_sim_median", float("nan"))) for c in fit["design"]["ids"]], fit["ward"][2])
                rows.append(dict(model=tag, statistic="U09: ONE threshold on gene_body_sim_median (gene bodies sharing exact 20-mers) against the two-group cut",
                                 note=f"threshold {thr:.3f}: {acc:.3f} of {nn} loci fall on the same side as in the cut; Jaccard of the smaller group {jac:.2f}"))
                for c, g in zip(fit["design"]["ids"], fit["ward"][2]):
                    asg.append(dict(model=tag, cluster_id=c, group_at_k2=int(g), hap=R.qc.loc[c, "hap"], family_id=R.qc.loc[c, "family_id"], n_members=int(R.qc.loc[c, "n_members_found"]),
                                    two_group_cut_passes_types_rule=bool(2 in fit.get("types_supported_k", [])),
                                    **{n: tab.get(c, {}).get(n, float("nan")) for n in ("spacer_sim_median", "gene_body_sim_median", "raw__sim_median", "raw__uninterrupted_step_fraction", "raw__class_dominance")}))
            ks = sorted(fit["ward"])
            des = fit["design"]
            ent = [n for n in des["names"] if n in added]
            for k in ks:
                v = np.array(fit["null"]["gaussian"][k])
                rows.append(dict(model=tag, k=k, n_loci=fit["n"], n_features=len(des["names"]), added_features_in_model=";".join(ent),
                                 added_features_dropped=";".join(f'{r["feature"]} ({r["reason"]})' for r in des["log"] if r["feature"] in added and r["decision"] == "dropped"),
                                 silhouette=fit["silhouette"][k], NEG_unimodal_reference_q95=float(np.percentile(v, 95)),
                                 p_silhouette=(1 + int((v >= fit["silhouette"][k] - 1e-12).sum())) / (1 + len(v)),
                                 subsample_ari_median=float(np.median(fit["subsample_ari"][k])), subsample_ari_q25=float(np.percentile(fit["subsample_ari"][k], 25)),
                                 subsample_ari_q75=float(np.percentile(fit["subsample_ari"][k], 75)), types_rule=f"P <= {tr['alpha']} / {len(ks)} and ARI >= {tr['min_subsample_ari']}",
                                 verdict=fit["verdict"][:60]))
        save = (list(F.F_SHAPE), dict(F.F_GROUP), dict(F.F_TRANSFORM))
        try:
            for mn in (5, 7):
                elig = R.ids(mn)
                self.guard()
                t0 = time.time()
                fit0 = SH.fit(table, elig, fam, R.cfg, np.random.default_rng(R.cfg["seed"]))
                summarise(f"minimum {mn}: 0.1.0 model features only (reference)", fit0, cand)
                for n in cand:
                    F.F_GROUP[n] = "added_" + A.ADD_F_GROUP[n]
                    F.F_TRANSFORM[n] = "identity"
                    if n not in F.F_SHAPE:
                        F.F_SHAPE.append(n)
                fit1 = SH.fit(table, elig, fam, R.cfg, np.random.default_rng(R.cfg["seed"]))
                summarise(f"minimum {mn}: 0.1.0 model features + added features (sensitivity, not predeclared)", fit1, cand)
                if "pca" in fit1:
                    for j in range(2):
                        ld = sorted(zip(fit1["design"]["names"], fit1["pca"]["loadings"][j]), key=lambda t: -abs(t[1]))[:5]
                        rows.append(dict(model=f"minimum {mn}: with added features", statistic=f"axis {j + 1}: share of variance {fit1['pca']['ratio'][j]:.3f}; largest loadings",
                                         note="; ".join(f"{a} {b:+.2f}" for a, b in ld)))
                F.F_SHAPE[:] = save[0]
                F.F_GROUP.clear()
                F.F_GROUP.update(save[1])
                F.F_TRANSFORM.clear()
                F.F_TRANSFORM.update(save[2])
                self.log(f"  sens: minimum {mn} fitted twice in {time.time() - t0:.0f} s")
        finally:
            F.F_SHAPE[:] = save[0]
            F.F_GROUP.clear()
            F.F_GROUP.update(save[1])
            F.F_TRANSFORM.clear()
            F.F_TRANSFORM.update(save[2])
        write_tsv(self.p("continuum_with_added_features_assignments.tsv"), asg, None,
                  R.head("two-group Ward cut of every sensitivity fit, one row per locus and fit; a cut is a candidate cut unless two_group_cut_passes_types_rule is True; "
                         "the added features were chosen after the continuum result was seen: a passing cut here is a SENSITIVITY result, not a type of record"))
        write_tsv(self.p("continuum_with_added_features.tsv"), rows, None,
                  R.head("does the continuum verdict of the run change when the added features enter the shape model? SENSITIVITY only: the added features were chosen after the continuum result was seen",
                         "same rules as the run (feature kept if defined in >= 95 % of the eligible loci; zero-IQR features dropped; redundancy rule; group weights; types rule); minimum 7 = the size from which the partition and gradient features are defined",
                         "the reference rows refit the 0.1.0 model here with another random stream than the run: their numbers differ slightly from the run tables"))
        return rows

    # ---------------------------------------------------------------- named loci
    def named_clusters(self):
        R = self.R
        out = []
        ids = set(R.all_ids(3))
        e = R.ext[R.ext.index.isin(ids)]
        for k, rx in NAMED.items():
            x = e[e.family_name.fillna("").str.lower().str.contains(rx, regex=True)]
            if not len(x):
                out.append(dict(named_locus=k, hap="", cluster_id="", note="NOT IN THE CLUSTER TABLE (protein-coding LiftOn genes only)"))
                continue
            for hap in R.haps:
                h = x[x.hap == hap].sort_values("n_members", ascending=False)
                for rk, cid in enumerate(h.index[:3], 1):
                    rep = R.qc.loc[cid, "physical_locus_representative"]
                    out.append(dict(named_locus=k, hap=hap, cluster_id=cid, rank_by_members=rk,
                                    note=("largest cluster of the name in this haplotype" if rk == 1 else f"cluster {rk} of the name by members")
                                    + ("" if rep == cid else f"; second family label of the locus counted once as {rep} (not in the counts)")))
        return out

    def step_named(self):
        R = self.R
        tab = self.feature_table()
        fl = read_tsv(self.p("cluster_pattern_flags.tsv"), keep_default_na=False).set_index("cluster_id") if os.path.exists(self.p("cluster_pattern_flags.tsv")) else None
        segs = read_tsv(self.p("cluster_subarrays.tsv"), dtype={"cutoff_key": str}, keep_default_na=False) if os.path.exists(self.p("cluster_subarrays.tsv")) else None
        l08 = load_l08_states()
        rec, strip, mat = [], [], []
        keep = ["n_members", "spacing_structure", "boundary_step_bp", "boundary_other_genes", "boundary_other_gene_labels", "p_position_null", "q_position_null", "p_step_shuffle_null",
                "q_step_shuffle_null", "n_strand_runs", "strand_runs", "spacing_trend_state", "n_intervening_own_label_elsewhere", "n_intervening_same_family_unit",
                "n_intervening_broad_label_only", "n_intervening_other_family_unit", "n_intervening_no_catalogue_label", "other_family_unit_gene_share", "other_family_units",
                "spacer_jaccard_median", "spacer_sim_lowcomplexity_removed_median", "spacer_length_ratio_max_over_min", "gene_body_jaccard_median", "n_self_offset_pairs",
                "n_separate_copy_pairs", "tandem_unit_offset_bp_median", "members_in_self_offset_alignment", "members_in_separate_copy_sd_blocks", "raw__class_dominance", "raw__cooriented_fraction", "raw__uninterrupted_step_fraction", "raw__intervening_unit_fraction", "raw__sim_median",
                "n_other_catalogue_families", "other_family_gene_share", "steps_with_other_family_fraction", "other_families", "n_subarrays", "largest_subarray_share",
                "spacing_cp_p", "n_class_segments", "class_cp_supported_cutoffs", "spacing_trend_rho_chrom_order", "spacing_trend_p", "identity_bp_distance_rho",
                "raw__identity_rank_distance_rho", "spacer_sim_median", "spacer_sim_te_excluded_median", "gene_body_sim_median", "spacer_minus_genebody_kmer_sim",
                "unit_pairs_spacer_shared_given_gene_shared", "n_unit_pairs_gene_shared", "spacer_adjacent_identity_median", "n_spacers_used", "te_bp_share_of_spacers",
                "te_share_spacers_over_chrom", "steps_with_te_fraction", "te_bp_share_of_member_bodies", "n_intra_cluster_sd_pairs", "n_intra_cluster_blocks",
                "members_in_intra_cluster_sd_blocks", "members_with_L08_state", "members_tree_eligible_share", "members_fragment_share", "L08_states"]
        named = self.named_clusters()
        for nl in named:
            c = nl["cluster_id"]
            if not c:
                rec.append(nl)
                continue
            r = dict(nl, **{k: v for k, v in R.meta(c).items() if k != "cluster_id"})
            for k in keep:
                r[k] = tab[c].get(k, "")
            if fl is not None and c in fl.index:
                r["flags_true"] = ";".join(n for n in A.FLAG_NAMES if str(fl.loc[c, n]) == "True")
                r["flags_not_evaluable"] = ";".join(n for n in A.FLAG_NAMES if str(fl.loc[c, n]) == "")
            rec.append(r)
            us = R.units[c]
            lab = R.labels.get(c, {}).get(R.display, {})
            sg = {}
            if segs is not None:
                for s in segs[(segs.cluster_id == c)].to_dict("records"):
                    if s["segmentation"] == "spacing" or s["cutoff_key"] == R.display:
                        for o in range(int(s["first_member_order"]), int(s["last_member_order"]) + 1):
                            sg[(s["segmentation"], o)] = int(s["segment"])
            mo = 0
            for u in us:
                if u["is_core"]:
                    mo += 1
                strip.append(dict(named_locus=nl["named_locus"], hap=nl["hap"], cluster_id=c, unit_order=u["order"], unit_kind=u["unit_kind"], member_order=mo if u["is_core"] else "",
                                  gene_id=u["gene_id"], chrom=u["chrom"], start0=u["start0"], end=u["end"], strand=u["strand_chrom"],
                                  class_display=lab.get(u["gene_id"], "") if u["is_core"] else "", other_family_id=u["other_family_id"],
                                  subarray=sg.get(("spacing", mo), "") if u["is_core"] else "", class_segment_display=sg.get(("class path", mo), "") if u["is_core"] else "",
                                  L08_state=l08.get(f'{nl["hap"]}|{u["gene_id"]}', "") if u["is_core"] else "",
                                  description=str(u.get("detail", "")).split("desc=")[-1]))
            for r_ in self.matrix_rows(c):
                mat.append(dict(named_locus=nl["named_locus"], block=f'{nl["hap"]} x {nl["hap"]}', cluster_i=c, cluster_j=c, i=r_[0], j=r_[1], gene_i=r_[2], gene_j=r_[3],
                                similarity=r_[4], identity=r_[5], coverage=r_[6]))
        # the rectangle between the two haplotypes of each named locus (the store pools both haplotypes of a family)
        for k in NAMED:
            pr = {n["hap"]: n["cluster_id"] for n in named if n["named_locus"] == k and n["cluster_id"] and n.get("rank_by_members", 1) == 1}
            if len(pr) == 2 and len(R.haps) == 2 and R.qc.loc[pr[R.haps[0]], "family_id"] == R.qc.loc[pr[R.haps[1]], "family_id"]:
                ha, hb = R.haps
                st = R.store.get(R.qc.loc[pr[ha], "family_id"])
                if st is None:
                    continue
                ga, ma = members(R.units[pr[ha]]), members(R.units[pr[hb]])
                for a, u in enumerate(ga, 1):
                    i = st[0].get(f'{ha}|{u["gene_id"]}')
                    for b, w_ in enumerate(ma, 1):
                        j = st[0].get(f'{hb}|{w_["gene_id"]}')
                        ok = i is not None and j is not None
                        mat.append(dict(named_locus=k, block=f"{ha} x {hb}", cluster_i=pr[ha], cluster_j=pr[hb], i=a, j=b, gene_i=u["gene_id"], gene_j=w_["gene_id"],
                                        similarity=float(st[1][i, j]) if ok else float("nan"), identity=float(st[2][i, j]) if ok else float("nan"),
                                        coverage=float(st[3][i, j]) if ok else float("nan")))
        write_tsv(self.p("named_loci_record.tsv"), rec, None, R.head("the named loci: largest cluster of the family name per haplotype under THIS cluster rule; features and flags (see the dictionary and the flag rules)"))
        write_tsv(self.p("named_loci_gene_strip.tsv"), strip, None,
                  R.head("gene order strips of the named loci: every unit of the path in coordinate order (members, other genes, pseudogene records, assembly gaps); class_display = sequence class at the display cut-off; "
                         "subarray = A2 spacing segment; L08_state = per-copy state of the L08 candidate tables (TRIM / C-type lectin only), never the LiftOn transfer flag"))
        write_tsv(self.p("named_loci_ordered_similarity_matrix.tsv"), mat, None,
                  R.head("A8 for the named loci: protein similarity, members in genomic order; blocks 'Gar x Gar' and 'Mac x Mac' (i < j) and the full rectangle 'Gar x Mac' (i = Gar member order, j = Mac member order)",
                         "similarity = identical positions / longer protein; NaN = no protein"))
        return rec

    # ---------------------------------------------------------------- plot-ready tables
    def step_plot(self):
        R = self.R
        pd_ = os.path.join(self.out, "plot_ready")
        os.makedirs(pd_, exist_ok=True)
        fl = read_tsv(self.p("cluster_pattern_flags.tsv"), keep_default_na=False)
        pcs = read_tsv(os.path.join(R.dir, "cluster_architecture_pca_scores.tsv")).set_index("cluster_id")
        named = {n["cluster_id"]: n["named_locus"] + ("" if n.get("rank_by_members", 1) == 1 else f' (cluster {n["rank_by_members"]})') for n in self.named_clusters() if n["cluster_id"]}
        rows = []
        for r in fl.to_dict("records"):
            c = r["cluster_id"]
            if str(r.get("counted_once", "True")) != "True":
                continue
            rows.append(dict(cluster_id=c, hap=r["hap"], family_name=r["family_name"], chrom=r["chrom"], n_members=r["n_members"],
                             axis1=pcs.loc[c, "PC1"] if c in pcs.index else "", axis2=pcs.loc[c, "PC2"] if c in pcs.index else "",
                             in_primary_model=c in pcs.index, named_locus=named.get(c, ""), **{n: r[n] for n in A.FLAG_NAMES},
                             n_flags_set2=r["n_flags_set2"], n_flags_set1=r["n_flags_set1"]))
        ld = read_tsv(os.path.join(R.dir, "cluster_architecture_pca_loadings.tsv"))
        ev = ld[ld.feature == "explained variance ratio"]
        write_tsv(os.path.join(pd_, "PLOT_i_fingerprint_map.tsv"), rows, None,
                  R.head("panel (i): every cluster on the two axes of the primary model of the run (minimum 5; clusters of 3-4 genes have no axis score) with the descriptive flags",
                         f"axis 1 / axis 2 share of variance: {ev['PC1'].iloc[0] if len(ev) else ''} / {ev['PC2'].iloc[0] if len(ev) else ''}; loadings in the run table cluster_architecture_pca_loadings.tsv"))
        for src, dst, note in (("pattern_flag_counts.tsv", "PLOT_ii_flag_counts.tsv", "panel (ii): flag counts per haplotype"),
                               ("pattern_flag_overlap_long.tsv", "PLOT_ii_flag_overlap.tsv", "panel (ii): overlaps"),
                               ("family_flag_profiles.tsv", "PLOT_iii_family_profiles.tsv", "panel (iii): per-family flag profiles Gar vs Mac"),
                               ("homologous_pair_flag_agreement.tsv", "PLOT_iii_pair_agreement.tsv", "panel (iii): agreement inside homologous cluster pairs vs NEG- re-pairing"),
                               ("named_loci_ordered_similarity_matrix.tsv", "PLOT_iv_named_loci_similarity_matrix.tsv", "panel (iv): ordered similarity matrices"),
                               ("named_loci_gene_strip.tsv", "PLOT_iv_named_loci_gene_strip.tsv", "panel (iv): gene order strips"),
                               ("named_loci_record.tsv", "PLOT_iv_named_loci_record.tsv", "panel (iv): numbers beside the strips")):
            d = read_tsv_or_none(self.p(src), keep_default_na=False) if os.path.exists(self.p(src)) else None
            if d is not None:
                write_tsv(os.path.join(pd_, dst), d, None, R.head(note + f" (copy of {src})"))
        v = []
        for src, test in (("family_architecture_similarity_test.tsv", "A6 same-family clusters alike (label-permutation null)"),
                          ("fingerprint_damage_real_loci.tsv", "A7 element removal on real loci"),
                          ("continuum_with_added_features.tsv", "continuum verdict with the added features")):
            d = read_tsv_or_none(self.p(src), keep_default_na=False) if os.path.exists(self.p(src)) else None
            if d is not None:
                d.insert(0, "validation_test", test)
                v.append(d)
        if v:
            write_tsv(os.path.join(pd_, "PLOT_v_validation_tests.tsv"), pd.concat(v, ignore_index=True), None,
                      R.head("panel (v): the two validation tests added in 0.2.0 + the continuum sensitivity, stacked (columns differ per test; empty = not applicable)",
                             "the synthetic POS- / NEG- cells are in RESULTS\\additions_2026-12-01\\additions_control_results.tsv"))
        return len(rows)

    # ---------------------------------------------------------------- composition table + dictionary
    def write_composition(self):
        R = self.R
        rows = []
        for c in R.ids(3):
            us = R.units[c]
            lab = R.labels.get(c, {}).get(R.display, {})
            cnt = {}
            for u in us:
                if u["is_core"]:
                    k = ("member sequence class (display cut-off)", lab.get(u["gene_id"], "?"))
                elif u["unit_kind"] == "other_gene":
                    of = [x for x in str(u["other_family_id"]).split(";") if x]
                    k = ("other catalogue family", ";".join(of)) if of else ("gene of no catalogue family", "")
                else:
                    k = (u["unit_kind"].replace("_", " "), "")
                cnt[k] = cnt.get(k, 0) + 1
            for (kind, label), n in sorted(cnt.items(), key=lambda t: (t[0][0], -t[1])):
                rows.append(dict(cluster_id=c, component_kind=kind, component=label, n_units=n))
        write_tsv(self.p("cluster_composition.tsv"), rows, None,
                  R.head("A1: composition of each cluster span by component: member sequence classes (display cut-off, colour only), genes of other catalogue families (family id), genes of no catalogue family, pseudogene records, assembly gaps"))
        write_tsv(self.p("additions_feature_dictionary.tsv"), A.dictionary_rows(), None, R.head("dictionary of the added features; none is predeclared in the shape model"))


def run(run_dir, out_dir, big_dir, steps=None, log=print, force=False, **kw):
    """every finished step leaves a marker (step_<name>.done, with the hash of the settings): a resumed command skips it
    unless force=True; the long steps path and spacer also resume inside from their per-cluster checkpoints"""
    ad = Additions(run_dir, out_dir, big_dir, log=log, **kw)
    steps = steps or ALL_STEPS
    t0 = time.time()
    key = hashlib.sha1(json.dumps(dict(ad.key, limit=ad.limit, te=ad.te_bed or ad.te_dir), sort_keys=True, default=str).encode()).hexdigest()[:10]
    log(f"{A.VERSION} | run {ad.R.name} | steps {', '.join(steps)} | free memory {free_mb():.0f} MB")
    for s in steps:
        mk = ad.p(f"step_{s}.done")
        if not force and os.path.exists(mk) and open(mk).read().split()[:1] == [key]:
            log(f" step {s}: finished earlier (marker {os.path.basename(mk)}); skipped")
            continue
        ts = time.time()
        getattr(ad, "step_" + s)()
        if s == "path":
            ad.write_composition()
        with open(mk, "w") as fh:
            fh.write(f"{key} {time.strftime('%Y-%m-%d %H:%M:%S')} {time.time() - ts:.0f} s\n")
        log(f" step {s} done in {time.time() - ts:.0f} s (total {time.time() - t0:.0f} s)")
    return ad
