"""family: the family run of HOGweave as launcher commands for ANY declared unit table (lane WL142, items MS15 and MS07, 18 Dec 2026).

    python -B hogweave_cli.py family units      --units U.tsv --out OUT
    python -B hogweave_cli.py family catalogue  --units U.tsv --round 0 --model lifton=Gar=Gar.gff3 --model lifton=Mac=Mac.gff3 --out OUT
    python -B hogweave_cli.py family import-b4  --b4-dir B4 --family TRIM --b4-coordinates "1-based closed" --out OUT
    python -B hogweave_cli.py family levels     --catalogue OUT/catalogue.tsv --level orthogroup=OG.tsv --level hog=HOG.tsv --out OUT
    python -B hogweave_cli.py family clusters   --catalogue OUT/catalogue.tsv --gap 500000 --min-members 3 --out OUT
    python -B hogweave_cli.py family compare-clusters --members OUT/cluster_members.tsv --record T.tsv --record-coordinates "1-based closed" ... --out OUT
    python -B hogweave_cli.py family trees      --catalogue OUT/catalogue.tsv --b4-dir B4 --family TRIM --b4-coordinates "1-based closed" --out OUT
    python -B hogweave_cli.py family export     --run-dir OUT
    python -B hogweave_cli.py family run        --config run.json --out OUT

The unit table is the only way a family enters: columns unit_id, copy_id (`<Hap>:<record id>`), membership_basis (`<kind>:<id>`, kinds in
BASIS_KINDS). A label or a name is never a basis: `legacy_label:` and `stored_unit:` rows are refused unless --allow-label-seeded is given,
and then every output says that its units are label-seeded (parity and regression only). Copies are joined by the copy id only.

Catalogue round 0 takes model sources only (gene models of LiftOn, BRAKER3, protein-to-genome models, pseudogene records). An interval
without a model enters only as a recovered copy of round >= 1, with its query set. A stored B4 run folder is read by `import-b4` (regression).

Every table carries the provenance line, `# coordinates: 0-based half-open`, its maturity and the guard mark; GUARD_MANIFEST_<step>.json
stands beside it (weaveguard.py, the bridge of WeaveSuite). Without a guard configuration the mark is RAW / UNBOUND, the exit code stays 0.
A table that does not state its coordinate base is refused."""
import collections
import hashlib
import json
import os
import re
import sys
import time

from . import VERSION as PKG_VERSION, CONTRACT
from . import contract as K
from . import maturity as MT
from . import portcommon as PC
from . import transcripts as TX
from . import weaveguard as WG

NAME = "hogweave.family"
VERSION = "0.1.0"
LEVELS_WRITTEN = ["copy", "cluster", "locus", "component", "orthogroup", "hog", "tree_group", "family"]

UNIT_COLS = ["unit_id", "copy_id", "membership_basis"]
BASIS_KINDS = {
    "orthogroup": "orthology group of an OrthoFinder run (id of the run's table)",
    "n0_group": "N0 hierarchical orthogroup",
    "n0_architecture": "N0 group split by InterPro architecture (unit rule of workflow step 5)",
    "sequence_network": "community of the sequence network (a column until its planted test passes, MS06)",
    "domain_architecture": "InterPro / Pfam accessions of the representing protein",
    "tree": "clade of a gene tree",
    "recovered_by_query": "copy found by the recovery search of a fixed query set (workflow step 8)",
    "collapse_row": "row of the documented collapse table (PANTHER / Pfam clan / InterPro)",
}
LABEL_SEEDED = {
    "legacy_label": "catalogue label of the old definition (description text + orthogroup, rule M046)",
    "stored_unit": "family unit of a stored run, seeded by labels and domain screens",
}
LABEL_NOTE = "label-seeded units (basis legacy_label / stored_unit): parity and regression only, not a unit basis; CopyWeave reads them as 'not met'"
COPY_RE = re.compile(r"^([A-Za-z][A-Za-z0-9]*):(\S+)$")
ID_RE = re.compile(r"^[A-Za-z0-9][A-Za-z0-9_.\-]*$")
BASES = {"0-based half-open": 0, "1-based closed": 1}
GENE_TYPES = TX.GENE_TYPES
EXIT_REFUSED = 3

CAT_COLS = ["copy_id", "haplotype", "record_id", "unit_ids", "contig", "start0", "end", "strand", "layer", "count_eligible", "count_why",
            "source", "source_record", "source_feature_type", "source_file_md5", "other_source_records", "model_transcript", "model_source",
            "cds_bp", "exon_bp", "n_exons", "n_transcripts"] + WG.IDENTITY_COLS
CLUSTER_COLS = ["cluster_id", "unit_id", "haplotype", "contig", "start0", "end", "n_members", "n_distinct_intervals", "identical_interval_members",
                "rank_in_unit_haplotype", "members", "rule"]
MEMBER_COLS = ["cluster_id", "unit_id", "copy_id", "rank_in_cluster", "contig", "start0", "end"]
OUTSIDE_COLS = ["unit_id", "copy_id", "haplotype", "contig", "start0", "end", "state", "run_size"]
LOCUS_COLS = ["locus_id", "haplotype", "contig", "start0", "end", "n_clusters", "cluster_ids", "unit_ids", "rule"]
COMPONENT_COLS = ["component_id", "cluster_ids", "unit_ids", "haplotypes", "n_anchors", "anchor_evidence", "state"]
LEVEL_COLS = ["copy_id", "unit_ids", "orthogroup", "hog", "network"]
TREE_COLS = ["copy_id", "unit_ids", "subset_id", "leaf_id", "tree_group", "group_kind", "group_N0", "assignment_state", "assignment_cause", "state"]
LEVEL_NAMES = ("orthogroup", "hog", "network")


class FamilyError(RuntimeError):
    """an input is refused; the message says why"""


# --------------------------------------------------------------------------------------------- small helpers
def md5(path):
    h = hashlib.md5()
    with open(path, "rb") as fh:
        for b in iter(lambda: fh.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def stated_base(path, prov, comments, override=""):
    """the coordinate base of a table: argument, provenance field `coordinates`, or a `# coordinates:` line; none -> refused"""
    cands = [override] if override else []
    if prov and prov.get("coordinates"):
        cands.append(prov["coordinates"])
    for c in comments:
        m = re.match(r"#\s*coordinates:\s*(.+)$", c.strip())
        if m:
            cands.append(m.group(1).strip())
    for c in cands:
        for name in BASES:
            if c.strip().startswith(name):
                return name
    raise FamilyError("%s: the table does not state its coordinate base ('0-based half-open' or '1-based closed'); refused" % path)


def to_half_open(base, start, end):
    s, e = int(start), int(end)
    return K.check_interval(*(K.from_1based_closed(s, e) if base == "1-based closed" else (s, e)))


def split_copy(copy_id):
    m = COPY_RE.match(str(copy_id))
    if not m:
        raise FamilyError("copy id %r is not <Hap>:<record id>" % copy_id)
    return m.group(1), m.group(2)


# --------------------------------------------------------------------------------------------- unit table
def check_units(rows, allow_label_seeded=False):
    """-> (accepted rows, refusals [(row number, copy, why)], label_seeded: bool). A row is refused, never repaired."""
    out, bad, seen, seeded = [], [], set(), False
    for i, r in enumerate(rows, 1):
        u, c, b = (str(r.get(k, "")).strip() for k in UNIT_COLS)
        why = ""
        kind, sep, val = b.partition(":")
        if not ID_RE.match(u):
            why = "unit_id %r is not an id (letters, digits, _ . - only; a name or text is refused)" % u
        elif not COPY_RE.match(c):
            why = "copy_id %r is not <Hap>:<record id>" % c
        elif not sep or not val or re.search(r"\s", val):
            why = "membership_basis %r is not <kind>:<id> (free text is refused)" % b
        elif kind in LABEL_SEEDED and not allow_label_seeded:
            why = "membership_basis %r is a label (%s); refused without --allow-label-seeded" % (b, LABEL_SEEDED[kind])
        elif kind not in BASIS_KINDS and kind not in LABEL_SEEDED:
            why = "membership_basis kind %r is not one of %s" % (kind, ", ".join(sorted(BASIS_KINDS)))
        elif (u, c) in seen:
            why = "copy %s listed twice in unit %s" % (c, u)
        if why:
            bad.append((i, c, why))
            continue
        seen.add((u, c))
        seeded = seeded or kind in LABEL_SEEDED
        out.append(dict(unit_id=u, copy_id=c, membership_basis=b))
    return out, bad, seeded


def read_units(path, allow_label_seeded=False):
    rows, cols, _, _ = K.read_tsv(path, with_meta=True)
    miss = [c for c in UNIT_COLS if c not in cols]
    if miss:
        raise FamilyError("%s: unit table without the column(s) %s (columns: unit_id, copy_id, membership_basis)" % (path, ", ".join(miss)))
    ok, bad, seeded = check_units(rows, allow_label_seeded)
    if bad:
        raise FamilyError("%s: %d row(s) refused, first: row %d %s: %s" % (path, len(bad), bad[0][0], bad[0][1], bad[0][2]))
    if not ok:
        raise FamilyError("%s: no unit row" % path)
    return ok, seeded


def units_by_copy(units):
    d = collections.defaultdict(set)
    for r in units:
        d[r["copy_id"]].add(r["unit_id"])
    return d


# --------------------------------------------------------------------------------------------- guard + writing
class Step:
    """one step of the family run: the guard is asked BEFORE any table is written; every table gets the mark; the manifest after"""

    def __init__(self, out, step, guard_config="", label_seeded=False, inputs=(), parameters=None, module="family"):
        self.out, self.step, self.files = os.path.abspath(out), step, []
        os.makedirs(self.out, exist_ok=True)
        self.page = WG.Page(self.out, guard_config)
        self.row = MT.lookup(module, step)
        self.label_seeded = label_seeded
        self.prov = K.provenance(module + " " + step, module=module, inputs=[str(x) for x in inputs],
                                 parameters=dict(parameters or {}), input_md5={os.path.basename(str(x)): md5(x) for x in inputs if x and os.path.isfile(str(x))})
        self.writer = MT.Writer(self.out, self.row)
        MT.announce(module, step)

    def ask(self, copy_ids):
        keys = sorted(set(copy_ids))
        self.page.ask([dict(object_key=k) for k in keys])
        return self.page

    def head(self):
        why = self.page.banner or self.page.why or ("" if self.page.answers else "no object was asked of the guard")
        h = ["guard: %s%s" % (self.page.mark, (" (" + why + ")") if why else "")]
        if self.label_seeded:
            h.append(LABEL_NOTE)
        return h

    def write(self, name, rows, cols, comments=()):
        p = os.path.join(self.out, name)
        rows = [dict(r) for r in rows]
        self._written = getattr(self, "_written", []) + [(p, rows, list(cols), list(comments))]
        self._put(p, rows, cols, comments)
        self.files.append(p)
        return p

    def _put(self, p, rows, cols, comments):
        prov = dict(self.prov, guard=self.page.mark, label_seeded=self.label_seeded)
        self.writer(p, rows, cols, prov, self.head() + list(comments))

    def _manifest(self):
        self.writer.finish(dict(self.prov, guard=self.page.mark))
        man = os.path.join(self.out, "MANIFEST_%s.tsv" % self.step)
        os.replace(os.path.join(self.out, "EXPORT_MANIFEST.tsv"), man)
        return man

    def finish(self):
        """tables, MANIFEST and GUARD_MANIFEST carry one mark: when the guard export changes the mark (a guard that fails at export),
        every table and the MANIFEST are written again with the final mark and the guard export is repeated on the new files"""
        written_mark = self.page.mark
        man = self._manifest()
        self.files.append(man)
        side = self.page.export(self.step, [f for f in self.files if os.path.isfile(f)])
        if self.page.mark != written_mark:
            self.writer = MT.Writer(self.out, self.row)
            for p, rows, cols, comments in getattr(self, "_written", []):
                self._put(p, rows, cols, comments)
            self._manifest()
            side = self.page.export(self.step, [f for f in self.files if os.path.isfile(f)])
        print("guard %s: %s; %s" % (self.step, self.page.mark, os.path.basename(side[-1]) if side else "no manifest"))
        return self.page.mark


def identity(page, copy_id):
    return page.identity(copy_id)


# --------------------------------------------------------------------------------------------- catalogue, round 0: model sources only
def parse_model_arg(text):
    """SOURCE=HAP=PATH (path may hold '=' only after the second one)"""
    parts = text.split("=", 2)
    if len(parts) != 3 or not all(parts):
        raise FamilyError("--model %r is not SOURCE=HAP=GFF3" % text)
    return parts[0], parts[1], parts[2]


def scan_gff3(path, wanted, id_prefixes=("gene-",), gene_types=GENE_TYPES):
    """stream a GFF3 (1-based closed, converted here) and keep the gene-level records whose id (ID without one of id_prefixes) is
    wanted; their transcripts and exon / CDS lines are kept when the parent line comes before the child (GFF3 order).
    -> {record id: dict(contig, start0, end, strand, type, ID, tx, gene_exons)}"""
    genes, tx_of = {}, {}
    with open(path, encoding="utf-8") as fh:
        for line in fh:
            if not line.strip() or line.startswith("#"):
                continue
            f = line.rstrip("\r\n").split("\t")
            if len(f) < 9:
                continue
            typ = f[2]
            if typ in gene_types:
                a = TX._attrs(f[8])
                gid = a.get("ID", "")
                rid = next((gid[len(p):] for p in id_prefixes if p and gid.startswith(p)), gid)
                if rid in wanted:
                    s0, e = K.from_1based_closed(f[3], f[4])
                    genes[gid] = dict(record_id=rid, contig=f[0], start0=s0, end=e, strand=f[6], type=typ, ID=gid, tx={}, gene_exons=[])
                continue
            if typ in ("exon", "CDS"):
                a = TX._attrs(f[8])
                s0, e = K.from_1based_closed(f[3], f[4])
                for par in a.get("Parent", "").split(","):
                    if par in tx_of:
                        genes[tx_of[par]]["tx"][par]["exons" if typ == "exon" else "cds"].append((s0, e))
                    elif par in genes and typ == "exon":
                        genes[par]["gene_exons"].append((s0, e))
                continue
            a = TX._attrs(f[8])
            par = a.get("Parent", "").split(",")[0]
            if a.get("ID") and par in genes:
                tx_of[a["ID"]] = par
                genes[par]["tx"].setdefault(a["ID"], dict(exons=[], cds=[]))
    return {g["record_id"]: g for g in genes.values()}


def catalogue_round0(units, models, id_prefixes=("gene-",)):
    """units: accepted unit rows; models: [(source, hap, path)] in the order of preference.
    -> (catalogue rows, rows not found in any model source)"""
    ubc = units_by_copy(units)
    want = collections.defaultdict(set)
    for c in ubc:
        h, rid = split_copy(c)
        want[h].add(rid)
    found = collections.defaultdict(list)                     # copy -> [(source, hap, path, md5, record)]
    for src, hap, path in models:
        if hap not in want:
            continue
        m5 = md5(path)
        for rid, g in scan_gff3(path, want[hap], id_prefixes).items():
            found["%s:%s" % (hap, rid)].append((src, hap, path, m5, g))
    rows, missing = [], []
    for c in sorted(ubc):
        h, rid = split_copy(c)
        if c not in found:
            missing.append(dict(copy_id=c, haplotype=h, record_id=rid, unit_ids=";".join(sorted(ubc[c])),
                                state="not in a model source of round 0: an interval without a model enters only as a recovered copy (round >= 1)"))
            continue
        src, hap, path, m5, g = found[c][0]
        m = TX.model_of_gene(g["ID"], g)
        rows.append(dict(copy_id=c, haplotype=h, record_id=rid, unit_ids=";".join(sorted(ubc[c])), contig=g["contig"], start0=g["start0"], end=g["end"],
                         strand=g["strand"], layer="model source round 0: %s %s" % (src, g["type"]), count_eligible="yes", count_why="gene model of a model source",
                         source=src, source_record=g["ID"], source_feature_type=g["type"], source_file_md5=m5,
                         other_source_records=";".join("%s:%s:%s:%d-%d" % (s, x["ID"], x["contig"], x["start0"], x["end"]) for s, _, _, _, x in found[c][1:]),
                         model_transcript=m["model_transcript"], model_source=m["model_source"], cds_bp=m["cds_bp"], exon_bp=m["exon_bp"],
                         n_exons=m["n_exons"], n_transcripts=m["n_transcripts"]))
    return rows, missing


def read_catalogue(path):
    rows, cols, prov, com = K.read_tsv(path, with_meta=True)
    base = stated_base(path, prov, com)
    for r in rows:
        r["start0"], r["end"] = to_half_open(base, r["start0"] if "start0" in r else r["start"], r["end"])
    if "copy_id" not in cols or "unit_ids" not in cols:
        raise FamilyError("%s: not a catalogue of `family catalogue` (copy_id, unit_ids)" % path)
    bad = [r["copy_id"] for r in rows if PC.no_group(r["copy_id"])]
    if bad:
        raise FamilyError("%s: copy id %r is a state text or blank, not an id (%d rows); refused" % (path, bad[0], len(bad)))
    seen = collections.Counter(r["copy_id"] for r in rows)
    dup = sorted(k for k, n in seen.items() if n > 1)
    if dup:                                     # verifier WL135 attack: one id twice made a cluster of 3 from 2 copies
        raise FamilyError("%s: copy id %s is listed %d times (%d duplicated ids); one row per copy, refused" % (path, dup[0], seen[dup[0]], len(dup)))
    return rows, prov or {}


def recovered_rows(prev, recovered_path, rnd):
    """round >= 1: the previous catalogue plus recovered intervals (columns copy_id, unit_id, contig, start0|start, end, strand, query_set_id)"""
    rows, cols, prov, com = K.read_tsv(recovered_path, with_meta=True)
    base = stated_base(recovered_path, prov, com)
    need = ["copy_id", "unit_id", "contig", "end", "strand", "query_set_id"]
    miss = [c for c in need if c not in cols]
    if miss:
        raise FamilyError("%s: recovered table without %s" % (recovered_path, ", ".join(miss)))
    have = {r["copy_id"]: r for r in prev}
    out = [dict(r) for r in prev]
    m5 = md5(recovered_path)
    for r in rows:
        h, rid = split_copy(r["copy_id"])
        if not ID_RE.match(r["unit_id"]) or not ID_RE.match(r["query_set_id"]):
            raise FamilyError("%s: unit_id / query_set_id must be ids: %r %r" % (recovered_path, r["unit_id"], r["query_set_id"]))
        s0, e = to_half_open(base, r.get("start0", r.get("start")), r["end"])
        if r["copy_id"] in have:                              # the loop never removes a copy; a known copy gains the unit only
            x = have[r["copy_id"]]
            x["unit_ids"] = ";".join(sorted(set(x["unit_ids"].split(";")) | {r["unit_id"]}))
            continue
        out.append(dict(copy_id=r["copy_id"], haplotype=h, record_id=rid, unit_ids=r["unit_id"], contig=r["contig"], start0=s0, end=e, strand=r["strand"],
                        layer="recovered round %d (query set %s)" % (rnd, r["query_set_id"]), count_eligible="yes",
                        count_why="recovered interval; joins the unit of the query that found it", source="recovered", source_record=r["copy_id"],
                        source_feature_type="interval without a model", source_file_md5=m5, model_transcript="no model", model_source="no model"))
        have[r["copy_id"]] = out[-1]
    return out


# --------------------------------------------------------------------------------------------- import of a stored B4 run folder (regression)
B4_ELIGIBLE = ("supported", "candidate")


def read_b4(b4_dir, family, b4_coordinates):
    if b4_coordinates not in BASES:
        raise FamilyError("--b4-coordinates must be stated: '1-based closed' (L08 tables) or '0-based half-open'; a table without a stated base is refused")
    p = os.path.join(b4_dir, "B4_end_to_end_%s.tsv" % family)
    if not os.path.isfile(p):
        raise FamilyError("%s not found" % p)
    rows = K.read_tsv(p)
    info = {}
    pj = os.path.join(b4_dir, "B4_run_info_%s.json" % family)
    if os.path.isfile(pj):
        with open(pj, encoding="utf-8") as fh:
            info = json.load(fh)
    return rows, p, info


def import_b4(b4_dir, family, b4_coordinates):
    """-> (unit rows, catalogue rows, orthogroup rows, hog rows, table path, run info). Unit = the stored family unit (label-seeded);
    members = the count-eligible copies of the stored view (membership supported or candidate, interval not excluded)."""
    rows, p, info = read_b4(b4_dir, family, b4_coordinates)
    run = os.path.basename(os.path.normpath(b4_dir))
    units, cat, og, hog = [], [], [], []
    m5 = md5(p)
    for r in rows:
        elig = r["membership_state"] in B4_ELIGIBLE and r["excluded_interval"] == "False"
        if not elig:
            continue
        h, rid = split_copy(r["copy_id"])
        s0, e = to_half_open(b4_coordinates, r["start"], r["end"])
        units.append(dict(unit_id=family, copy_id=r["copy_id"], membership_basis="stored_unit:%s@%s" % (family, run)))
        cat.append(dict(copy_id=r["copy_id"], haplotype=h, record_id=rid, unit_ids=family, contig=r["chrom"], start0=s0, end=e, strand=r["strand"],
                        layer="stored catalogue: " + r["copy_class"], count_eligible="yes", count_why="membership %s; interval not excluded" % r["membership_state"],
                        source="B4_end_to_end_%s" % family, source_record=r.get("evidence_sources", ""), source_feature_type=r["copy_class"], source_file_md5=m5,
                        model_transcript="not assessed: stored catalogue", model_source="not assessed: stored catalogue"))
        if r.get("original_orthogroup"):
            og.append(dict(copy_id=r["copy_id"], group=r["original_orthogroup"], source="B4 original_orthogroup"))
        if r.get("hog_7sp_N2"):
            hog.append(dict(copy_id=r["copy_id"], group=r["hog_7sp_N2"], source="B4 hog_7sp_N2"))
    return units, cat, og, hog, p, info


# --------------------------------------------------------------------------------------------- levels
def read_level(path):
    rows, cols, prov, com = K.read_tsv(path, with_meta=True)
    if "copy_id" not in cols or "group" not in cols:
        raise FamilyError("%s: a level table has the columns copy_id and group (long form, one row per copy and group)" % path)
    d = collections.defaultdict(set)
    for r in rows:
        split_copy(r["copy_id"])
        if r["group"] and not K.is_state(r["group"]):
            d[r["copy_id"]].add(r["group"])
    return d


def levels(cat, level_tables):
    """level_tables: {level: path}. -> rows; a copy without a group gets a state text, never a group and never 0"""
    got = {lv: (read_level(p), md5(p)) for lv, p in level_tables.items()}
    out = []
    for c in cat:
        r = dict(copy_id=c["copy_id"], unit_ids=c["unit_ids"])
        for lv in LEVEL_NAMES:
            if lv not in got:
                r[lv] = "not assessed: no %s table given" % lv
                continue
            g, m5 = got[lv]
            gs = sorted(g.get(c["copy_id"], ()))
            r[lv] = ";".join(gs) if gs else "not found: copy absent from the %s table (md5 %s)" % (lv, m5[:8])
        out.append(r)
    return out


# --------------------------------------------------------------------------------------------- clusters (MS07)
def gap_runs(members, max_gap_bp):
    """members: dicts with copy_id, contig, start0, end (0-based half-open) of ONE unit on ONE haplotype.
    Linkage of the legacy rule of record (gfcrank.legacy_gap_clusters, M047): sorted by (contig, start, end, id); a new run starts on
    another contig or when start0 - running maximum end > max_gap_bp (bases between them). -> list of runs (lists of members)"""
    pm = sorted(members, key=lambda m: (m["contig"], int(m["start0"]), int(m["end"]), m["copy_id"]))
    out, cur, cur_end, contig = [], [], None, None
    for m in pm:
        if cur and (m["contig"] != contig or int(m["start0"]) - cur_end > max_gap_bp):
            out.append(cur)
            cur = []
        cur.append(m)
        contig = m["contig"]
        cur_end = max(cur_end, int(m["end"])) if len(cur) > 1 else int(m["end"])
    if cur:
        out.append(cur)
    return out


def overlaps_any(iv, mask):
    c, s, e = iv
    return any(c == mc and s < me and e > ms for mc, ms, me in mask.get(c, ()))


def read_bed(path):
    """BED: 0-based half-open by the format"""
    d = collections.defaultdict(list)
    with open(path, encoding="utf-8") as fh:
        for line in fh:
            if not line.strip() or line.startswith(("#", "track", "browser")):
                continue
            f = line.rstrip("\r\n").split("\t")
            d[f[0]].append((f[0], int(f[1]), int(f[2])))
    return d


MIN_COUNTS = ("distinct-intervals", "ids")


def _distinct(run):
    return len({(m["contig"], int(m["start0"]), int(m["end"])) for m in run})


def _identical(run):
    by = collections.defaultdict(list)
    for m in run:
        by[(m["contig"], int(m["start0"]), int(m["end"]))].append(m["copy_id"])
    return ";".join("+".join(v) for v in by.values() if len(v) > 1)


def call_clusters(cat, gap=500_000, min_members=3, mask=None, eligible_only=True, min_counts="distinct-intervals"):
    """-> (clusters, members, outside). Cluster per unit and haplotype; cluster id <unit>_<Hap>_C<nn>, numbered by size (largest first),
    then contig, then start (the numbering of the table of record).
    min_counts: what the minimum counts: 'distinct-intervals' (default since the verify of 18 Dec: two ids at identical coordinates are one
    position) or 'ids' (every copy id; the earlier behaviour). Copies at identical intervals are listed in identical_interval_members."""
    if min_counts not in MIN_COUNTS:
        raise FamilyError("min_counts must be one of %s" % ", ".join(MIN_COUNTS))
    size = _distinct if min_counts == "distinct-intervals" else len
    by = collections.defaultdict(list)
    outside = []
    for c in cat:
        if eligible_only and c.get("count_eligible", "yes") != "yes":
            continue
        for u in c["unit_ids"].split(";"):
            if not u:
                continue
            if mask and overlaps_any((c["contig"], int(c["start0"]), int(c["end"])), mask):
                outside.append(dict(unit_id=u, copy_id=c["copy_id"], haplotype=c["haplotype"], contig=c["contig"], start0=c["start0"], end=c["end"],
                                    state="excluded: overlaps an excluded interval", run_size=""))
                continue
            by[(u, c["haplotype"])].append(c)
    clusters, members = [], []
    rule = "gap <= %d bp from the running maximum end, >= %d members (%s), per unit and haplotype" % (gap, min_members, "distinct intervals" if min_counts == "distinct-intervals" else "copy ids")
    for (u, h) in sorted(by):
        runs = gap_runs(by[(u, h)], gap)
        keep = sorted([r for r in runs if size(r) >= min_members], key=lambda r: (-len(r), r[0]["contig"], min(int(m["start0"]) for m in r)))
        for r in runs:
            if size(r) < min_members:
                for m in r:
                    outside.append(dict(unit_id=u, copy_id=m["copy_id"], haplotype=h, contig=m["contig"], start0=m["start0"], end=m["end"],
                                        state="single" if len(r) == 1 else ("below minimum" + (" (distinct intervals %d of %d ids)" % (_distinct(r), len(r)) if _distinct(r) != len(r) else "")),
                                        run_size=len(r)))
        for k, r in enumerate(keep, 1):
            cid = "%s_%s_C%02d" % (u, h, k)
            s0, e = min(int(m["start0"]) for m in r), max(int(m["end"]) for m in r)
            clusters.append(dict(cluster_id=cid, unit_id=u, haplotype=h, contig=r[0]["contig"], start0=s0, end=e, n_members=len(r), n_distinct_intervals=_distinct(r),
                                 identical_interval_members=_identical(r), rank_in_unit_haplotype=k, members=";".join(m["copy_id"] for m in r), rule=rule))
            for i, m in enumerate(r, 1):
                members.append(dict(cluster_id=cid, unit_id=u, copy_id=m["copy_id"], rank_in_cluster=i, contig=m["contig"], start0=m["start0"], end=m["end"]))
    return clusters, members, outside


def merge_loci(clusters, merge_gap=0, which="all", units_on_every_haplotype=False, unit_subset=None):
    """locus = merged cluster spans per haplotype (overlapping, or within merge_gap bp). which: all | largest (largest cluster per unit and
    haplotype); units_on_every_haplotype: only units with a cluster on every haplotype of the table; unit_subset: only these units."""
    cl = [c for c in clusters if unit_subset is None or c["unit_id"] in unit_subset]
    if units_on_every_haplotype:
        haps = {c["haplotype"] for c in cl}
        uh = collections.defaultdict(set)
        for c in cl:
            uh[c["unit_id"]].add(c["haplotype"])
        cl = [c for c in cl if uh[c["unit_id"]] == haps]
    if which == "largest":
        cl = [c for c in cl if int(c["rank_in_unit_haplotype"]) == 1]
    by = collections.defaultdict(list)
    for c in cl:
        by[(c["haplotype"], c["contig"])].append(c)
    loci = []
    rule = "cluster spans merged when overlapping or within %d bp, per haplotype; clusters: %s%s%s" % (merge_gap, which, "; units with a cluster on every haplotype" if units_on_every_haplotype else "",
                                                                                                    "; %d declared units" % len(unit_subset) if unit_subset is not None else "")
    n = collections.Counter()
    for (h, ctg) in sorted(by):
        cur = []
        for c in sorted(by[(h, ctg)], key=lambda c: (int(c["start0"]), int(c["end"]))):
            if cur and int(c["start0"]) - max(int(x["end"]) for x in cur) > merge_gap:
                loci.append(cur)
                cur = []
            cur.append(c)
        if cur:
            loci.append(cur)
    out = []
    for grp in loci:
        h = grp[0]["haplotype"]
        n[h] += 1
        out.append(dict(locus_id="%s_L%04d" % (h, n[h]), haplotype=h, contig=grp[0]["contig"], start0=min(int(c["start0"]) for c in grp),
                        end=max(int(c["end"]) for c in grp), n_clusters=len(grp), cluster_ids=";".join(c["cluster_id"] for c in grp),
                        unit_ids=";".join(sorted({c["unit_id"] for c in grp})), rule=rule))
    return out, len(cl)


DEPENDENCY = ("independent", "shared", "partial", "circular", "unknown")


def components(clusters, members, anchors_path, min_anchors=1):
    """matched clusters across haplotypes from anchor pairs (copy_a, copy_b, evidence, dependency_class). Circular anchors (through
    transferred records or equal gene ids) are never used. Two clusters of one unit on two haplotypes match with >= min_anchors anchors."""
    rows = K.read_tsv(anchors_path)
    of = collections.defaultdict(set)
    for m in members:
        of[m["copy_id"]].add(m["cluster_id"])
    cinfo = {c["cluster_id"]: c for c in clusters}
    cnt, ev, unused = collections.Counter(), collections.defaultdict(set), 0
    for r in rows:
        dep = r.get("dependency_class", "")
        if dep not in DEPENDENCY:
            raise FamilyError("%s: dependency_class %r not one of %s" % (anchors_path, dep, ", ".join(DEPENDENCY)))
        if dep == "circular":
            unused += 1
            continue
        for a in of.get(r["copy_a"], ()):
            for b in of.get(r["copy_b"], ()):
                ca, cb = cinfo[a], cinfo[b]
                if ca["unit_id"] == cb["unit_id"] and ca["haplotype"] != cb["haplotype"]:
                    k = tuple(sorted((a, b)))
                    cnt[k] += 1
                    ev[k].add(r.get("evidence", ""))
    parent = {c["cluster_id"]: c["cluster_id"] for c in clusters}

    def find(x):
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x
    for (a, b), n in cnt.items():
        if n >= min_anchors:
            parent[find(a)] = find(b)
    grp = collections.defaultdict(list)
    for c in clusters:
        grp[find(c["cluster_id"])].append(c["cluster_id"])
    out = []
    for i, ids in enumerate(sorted(grp.values(), key=lambda x: sorted(x)[0]), 1):
        pairs = [k for k in cnt if k[0] in ids and cnt[k] >= min_anchors]
        out.append(dict(component_id="K%04d" % i, cluster_ids=";".join(sorted(ids)), unit_ids=";".join(sorted({cinfo[x]["unit_id"] for x in ids})),
                        haplotypes=";".join(sorted({cinfo[x]["haplotype"] for x in ids})), n_anchors=sum(cnt[k] for k in pairs),
                        anchor_evidence=";".join(sorted({e for k in pairs for e in ev[k] if e})),
                        state="matched across haplotypes" if len({cinfo[x]["haplotype"] for x in ids}) > 1 else "no anchored partner (not 'absent')"))
    return out, unused


# --------------------------------------------------------------------------------------------- parity with a table of record
def record_sets(path, base, unit_col, hap_col, members_col, sep=";", prefix_hap=False, filter_col="", filter_value=""):
    """wide record table (one row per cluster, members in one column) -> {(unit, hap): [(frozenset members, start0, end, row id)]}"""
    rows = K.read_tsv(path)
    d = collections.defaultdict(list)
    for r in rows:
        if filter_col and not r.get(filter_col, "").startswith(filter_value):
            continue
        h = r[hap_col]
        ms = [x for x in r[members_col].split(sep) if x]
        ms = frozenset(("%s:%s" % (h, x)) if prefix_hap else x for x in ms)
        s0, e = to_half_open(base, r["start"], r["end"])
        d[(r[unit_col], h)].append((ms, s0, e, r.get("cluster_id", "")))
    return d


def record_sets_long(clusters_path, members_path, base, unit_col, hap_col, filter_col="", filter_value=""):
    """record in two tables (clusters + cluster_members, as the export of record) -> as record_sets"""
    cl = {r["cluster_id"]: r for r in K.read_tsv(clusters_path) if not filter_col or r.get(filter_col, "").startswith(filter_value)}
    mem = collections.defaultdict(set)
    for r in K.read_tsv(members_path):
        if r["cluster_id"] in cl:
            mem[r["cluster_id"]].add(r["copy_id"])
    d = collections.defaultdict(list)
    for cid, r in cl.items():
        s0, e = to_half_open(base, r["start"], r["end"])
        d[(r[unit_col], r[hap_col])].append((frozenset(mem[cid]), s0, e, cid))
    return d


def compare(new_clusters, new_members, record):
    """-> (rows, summary). A cluster is equal when the member set is the same; the span is compared as well."""
    mem = collections.defaultdict(set)
    for m in new_members:
        mem[m["cluster_id"]].add(m["copy_id"])
    new = collections.defaultdict(list)
    for c in new_clusters:
        new[(c["unit_id"], c["haplotype"])].append((frozenset(mem[c["cluster_id"]]), int(c["start0"]), int(c["end"]), c["cluster_id"]))
    rows, s = [], collections.Counter()
    for key in sorted(set(new) | set(record)):
        a = {x[0]: x for x in new.get(key, [])}
        b = {x[0]: x for x in record.get(key, [])}
        for ms in set(a) | set(b):
            if ms in a and ms in b:
                st = "equal" if (a[ms][1], a[ms][2]) == (b[ms][1], b[ms][2]) else "same members, other span"
            else:
                st = "only in the new call" if ms in a else "only in the record"
            s[st] += 1
            rows.append(dict(unit_id=key[0], haplotype=key[1], state=st, new_cluster=a[ms][3] if ms in a else "", record_cluster=b[ms][3] if ms in b else "",
                             n_members=len(ms), new_span="%d-%d" % a[ms][1:3] if ms in a else "", record_span="%d-%d" % b[ms][1:3] if ms in b else ""))
    s["new clusters"] = sum(len(v) for v in new.values())
    s["record clusters"] = sum(len(v) for v in record.values())
    return rows, s


# --------------------------------------------------------------------------------------------- tree groups from a given B4 folder
def tree_groups(cat, b4_dir, family, b4_coordinates):
    rows, p, info = read_b4(b4_dir, family, b4_coordinates)
    st = {}
    ps = os.path.join(b4_dir, "B4_copy_states_%s.tsv" % family)
    if os.path.isfile(ps):
        st = {r["copy_id"]: r for r in K.read_tsv(ps)}
    e2e = {r["copy_id"]: r for r in rows}
    out = []
    for c in cat:
        r = st.get(c["copy_id"]) or e2e.get(c["copy_id"])
        if r is None:
            out.append(dict(copy_id=c["copy_id"], unit_ids=c["unit_ids"], tree_group="", state="not assessed: copy not in the tree folder %s" % os.path.basename(os.path.normpath(b4_dir))))
            continue
        g, kind = r.get("group", ""), r.get("group_kind", "")
        state = ("in a tree group (kind %s)" % kind) if g and kind else ("not in a tree group: %s%s" % (r.get("assignment_state", "") or r.get("tree_state", "") or "no state recorded",
                                                                                                        (" {%s}" % r["reason_code"]) if r.get("reason_code") else ""))
        out.append(dict(copy_id=c["copy_id"], unit_ids=c["unit_ids"], subset_id=r.get("subset_id", ""), leaf_id=r.get("leaf_id", ""), tree_group=g if g and kind else "",
                        group_kind=kind, group_N0=r.get("group_N0", ""), assignment_state=r.get("assignment_state", ""), assignment_cause=r.get("assignment_cause", ""), state=state))
    ver = str(info.get("gfcgraph_version") or info.get("version") or "")
    return out, p, ver


def scheme_is_author_rule(ver):
    m = re.search(r"(\d+)\.(\d+)\.(\d+)", ver or "")
    return bool(m) and tuple(int(x) for x in m.groups()) >= (0, 7, 6)


# --------------------------------------------------------------------------------------------- export (contract tables)
def export_tables(run_dir):
    cat, _ = read_catalogue(os.path.join(run_dir, "catalogue.tsv"))
    opt = lambda n: os.path.join(run_dir, n) if os.path.isfile(os.path.join(run_dir, n)) else ""
    lv = {r["copy_id"]: r for r in K.read_tsv(opt("levels.tsv"))} if opt("levels.tsv") else {}
    tg = {r["copy_id"]: r for r in K.read_tsv(opt("tree_groups.tsv"))} if opt("tree_groups.tsv") else {}
    cl = K.read_tsv(opt("clusters.tsv")) if opt("clusters.tsv") else []
    mem = K.read_tsv(opt("cluster_members.tsv")) if opt("cluster_members.tsv") else []
    loci = K.read_tsv(opt("loci.tsv")) if opt("loci.tsv") else []
    feats, links, xw, ann = [], [], [], []
    seen = set()

    def feat(level, body, label="", c=None, attrs=None):
        fid = K.fid(level, body)
        if fid in seen:
            return fid
        seen.add(fid)
        feats.append(dict(feature_id=fid, level=level, label=label or body, genome="", haplotype=(c or {}).get("haplotype", ""), contig=(c or {}).get("contig", ""),
                          start0=(c or {}).get("start0", ""), end=(c or {}).get("end", ""), strand=(c or {}).get("strand", ""),
                          coordinate_note="0-based half-open" if c else "", source_tool="HOGweave family", source_table=attrs.pop("_table") if attrs else "", attributes=attrs or {}))
        return fid
    cl_of = collections.defaultdict(list)
    for m in mem:
        cl_of[m["copy_id"]].append(m["cluster_id"])
    for c in cl:
        f = feat("cluster", c["cluster_id"], c=dict(c, strand="."), attrs=dict(_table="clusters.tsv", unit=c["unit_id"], n_members=c["n_members"]))
        links.append(dict(child_id=f, relation="cluster_of_family", parent_id=K.fid("family", c["unit_id"]), evidence="cluster of the unit", source_tool="HOGweave family", source_table="clusters.tsv"))
    for lo in loci:
        f = feat("locus", lo["locus_id"], c=dict(lo, strand="."), attrs=dict(_table="loci.tsv", rule=lo["rule"]))
        for cid in lo["cluster_ids"].split(";"):
            links.append(dict(child_id=K.fid("cluster", cid), relation="cluster_in_locus", parent_id=f, evidence="merged cluster span", source_tool="HOGweave family", source_table="loci.tsv"))
    for c in cat:
        f = feat("copy", c["copy_id"], label=c["copy_id"], c=c, attrs=dict(_table="catalogue.tsv", layer=c["layer"]))
        xw.append(dict(feature_id=f, tool="HOGweave", native_id=c["copy_id"], native_table="catalogue.tsv", note=c["layer"]))
        a = dict(feature_id=f, level="copy", genome="", haplotype=c["haplotype"], contig=c["contig"], start0=c["start0"], end=c["end"], strand=c["strand"])
        for u in c["unit_ids"].split(";"):
            feat("family", u, attrs=dict(_table="catalogue.tsv"))
            links.append(dict(child_id=f, relation="member_of_family", parent_id=K.fid("family", u), evidence="declared unit table", source_tool="HOGweave family", source_table="catalogue.tsv"))
        a["family"] = c["unit_ids"]
        for cid in cl_of.get(c["copy_id"], []):
            links.append(dict(child_id=f, relation="located_in_cluster", parent_id=K.fid("cluster", cid), evidence="cluster rule", source_tool="HOGweave family", source_table="cluster_members.tsv"))
        a["cluster"] = ";".join(cl_of.get(c["copy_id"], [])) or "not in a cluster"
        for lvname, lvl in (("orthogroup", "orthogroup"), ("hog", "hog")):
            v = lv.get(c["copy_id"], {}).get(lvname, "not assessed: no levels table")
            a[lvname] = v
            if v and not K.is_state(v):
                for g in v.split(";"):
                    feat(lvl, g, attrs=dict(_table="levels.tsv"))
                    links.append(dict(child_id=f, relation=REL[lvl], parent_id=K.fid(lvl, g), evidence="level table", source_tool="HOGweave family", source_table="levels.tsv"))
        t = tg.get(c["copy_id"], {})
        a["tree_group"] = t.get("tree_group") or t.get("state") or "not assessed: no tree folder"
        if t.get("tree_group"):
            feat("tree_group", t["tree_group"], attrs=dict(_table="tree_groups.tsv", kind=t.get("group_kind", "")))
            links.append(dict(child_id=f, relation=("member_of_residual_group" if t.get("group_kind") == "residual" else "member_of_tree_group"), parent_id=K.fid("tree_group", t["tree_group"]), evidence="tree group of a given B4 folder",
                              source_tool="HOGweave family", source_table="tree_groups.tsv"))
        ann.append(a)
    return feats, links, xw, ann


REL = {"orthogroup": "member_of_OG", "hog": "member_of_HOG"}
ANNOT_COLS = ["feature_id", "level", "genome", "haplotype", "contig", "start0", "end", "strand", "family", "cluster", "orthogroup", "hog", "tree_group"]


# --------------------------------------------------------------------------------------------- commands
def _allow(a):
    return bool(getattr(a, "allow_label_seeded", False))


def _fail(e):
    sys.stderr.write("refused: %s\n" % e)
    return EXIT_REFUSED


def cmd_units(a):
    try:
        rows, cols, _, _ = K.read_tsv(a.units, with_meta=True)
        miss = [c for c in UNIT_COLS if c not in cols]
        if miss:
            raise FamilyError("unit table without the column(s) %s" % ", ".join(miss))
    except FamilyError as e:
        return _fail(e)
    ok, bad, seeded = check_units(rows, _allow(a))
    S = Step(a.out, "units", a.guard_config, seeded, [a.units])
    S.ask([r["copy_id"] for r in ok])
    S.write("units_checked.tsv", [dict(r, **S.page.identity(r["copy_id"])) for r in ok], UNIT_COLS + WG.IDENTITY_COLS,
            ["%d rows accepted, %d refused; %d units" % (len(ok), len(bad), len({r["unit_id"] for r in ok}))])
    S.write("units_refused.tsv", [dict(row=i, copy_id=c, why=w) for i, c, w in bad], ["row", "copy_id", "why"])
    S.finish()
    print("units: %d accepted, %d refused" % (len(ok), len(bad)))
    return EXIT_REFUSED if bad else 0


def cmd_catalogue(a):
    try:
        units, seeded = read_units(a.units, _allow(a))
        if a.round == 0:
            if a.recovered or a.previous:
                raise FamilyError("round 0 takes model sources only; recovered intervals enter in round >= 1 (workflow step 2)")
            models = [parse_model_arg(x) for x in (a.model or [])]
            if not models:
                raise FamilyError("round 0 needs at least one --model SOURCE=HAP=GFF3")
            rows, missing = catalogue_round0(units, models, tuple(a.id_prefix or ["gene-"]))
            inputs = [a.units] + [m[2] for m in models]
        else:
            if not (a.recovered and a.previous):
                raise FamilyError("round >= 1 needs --previous (catalogue of the round before) and --recovered (intervals with their query set)")
            prev, _ = read_catalogue(a.previous)
            rows, missing = recovered_rows(prev, a.recovered, a.round), []
            inputs = [a.units, a.previous, a.recovered]
    except FamilyError as e:
        return _fail(e)
    S = Step(a.out, "catalogue", a.guard_config, seeded, inputs, dict(round=a.round, id_prefix=a.id_prefix or ["gene-"]))
    S.ask([r["copy_id"] for r in rows] + [r["copy_id"] for r in missing])
    for r in rows:
        r.update(S.page.identity(r["copy_id"]))
    S.write("catalogue.tsv", rows, CAT_COLS, ["one row per copy; round %d; %d copies; the first --model source that holds a copy is its record, the others are listed "
                                              "(model choice between sources is MS02, not done here)" % (a.round, len(rows))])
    S.write("not_in_model_source.tsv", missing, ["copy_id", "haplotype", "record_id", "unit_ids", "state"])
    S.finish()
    print("catalogue round %d: %d copies; %d copies of the unit table not in a model source" % (a.round, len(rows), len(missing)))
    return 0


def cmd_import_b4(a):
    try:
        units, cat, og, hog, p, info = import_b4(a.b4_dir, a.family, a.b4_coordinates)
    except FamilyError as e:
        return _fail(e)
    S = Step(a.out, "import-b4", a.guard_config, True, [p], dict(family=a.family, b4_coordinates=a.b4_coordinates))
    S.ask([r["copy_id"] for r in cat])
    for r in cat:
        r.update(S.page.identity(r["copy_id"]))
    S.write("units.tsv", units, UNIT_COLS, ["declared unit table of the stored family unit %s (count-eligible copies of the stored view)" % a.family])
    S.write("catalogue.tsv", cat, CAT_COLS, ["stored catalogue of %s (read only), %d count-eligible copies; gfcgraph %s" % (a.family, len(cat), info.get("gfcgraph_version", "not recorded"))])
    S.write("level_orthogroup.tsv", og, ["copy_id", "group", "source"])
    S.write("level_hog.tsv", hog, ["copy_id", "group", "source"])
    S.finish()
    print("import-b4 %s: %d copies, %d orthogroup rows, %d HOG rows" % (a.family, len(cat), len(og), len(hog)))
    return 0


def _levels_arg(items):
    d = {}
    for x in items or []:
        lv, sep, p = x.partition("=")
        if not sep or lv not in LEVEL_NAMES:
            raise FamilyError("--level %r is not LEVEL=PATH with LEVEL one of %s" % (x, ", ".join(LEVEL_NAMES)))
        d[lv] = p
    return d


def cmd_levels(a):
    try:
        cat, prov = read_catalogue(a.catalogue)
        tabs = _levels_arg(a.level)
        rows = levels(cat, tabs)
    except FamilyError as e:
        return _fail(e)
    S = Step(a.out, "levels", a.guard_config, bool(prov.get("label_seeded")), [a.catalogue] + list(tabs.values()))
    S.ask([r["copy_id"] for r in rows])
    S.write("levels.tsv", rows, LEVEL_COLS, ["levels are never summed; a copy without a group has a state text"])
    S.finish()
    print("levels: %d copies; %s" % (len(rows), ", ".join("%s %d with a group" % (lv, sum(1 for r in rows if not K.is_state(r[lv]))) for lv in LEVEL_NAMES)))
    return 0


def cmd_clusters(a):
    try:
        cat, prov = read_catalogue(a.catalogue)
        if a.units:
            units, seeded = read_units(a.units, _allow(a))
            ubc = units_by_copy(units)
            for c in cat:
                c["unit_ids"] = ";".join(sorted(ubc.get(c["copy_id"], ())))
        else:
            seeded = bool(prov.get("label_seeded"))
        mask = read_bed(a.exclude_intervals) if a.exclude_intervals else None
    except FamilyError as e:
        return _fail(e)
    inputs = [a.catalogue] + [x for x in (a.units, a.exclude_intervals, a.anchors, a.locus_units) if x]
    params = dict(gap=a.gap, min_members=a.min_members, min_counts=a.min_counts, locus_merge_gap=a.locus_merge_gap, locus_clusters=a.locus_clusters,
                  locus_units_on_every_haplotype=a.locus_units_on_every_haplotype, locus_units=a.locus_units)
    S = Step(a.out, "clusters", a.guard_config, seeded, inputs, params)
    cl, mem, outside = call_clusters(cat, a.gap, a.min_members, mask, min_counts=a.min_counts)
    S.ask([c["copy_id"] for c in cat])
    subset = None
    if a.locus_units:
        rows_, cols_, _, _ = K.read_tsv(a.locus_units, with_meta=True)
        if "unit_id" not in cols_:
            return _fail(FamilyError("%s: --locus-units needs a column unit_id" % a.locus_units))
        subset = {r["unit_id"] for r in rows_}
    loci, n_in = merge_loci(cl, a.locus_merge_gap, a.locus_clusters, a.locus_units_on_every_haplotype, subset)
    by_h = collections.Counter(c["haplotype"] for c in cl)
    S.write("clusters.tsv", cl, CLUSTER_COLS, ["%d clusters (%s); caller: port of gfcrank.legacy_gap_clusters (M047) to 0-based half-open" %
                                               (len(cl), ", ".join("%s %d" % kv for kv in sorted(by_h.items())))])
    S.write("cluster_members.tsv", mem, MEMBER_COLS)
    S.write("copies_outside_clusters.tsv", outside, OUTSIDE_COLS, ["every eligible copy that is in no cluster, with its state"])
    S.write("loci.tsv", loci, LOCUS_COLS, ["%d loci from %d clusters" % (len(loci), n_in)])
    not_made = []
    if a.anchors:
        comp, unused = components(cl, mem, a.anchors, a.min_anchors)
        S.write("components.tsv", comp, COMPONENT_COLS, ["%d anchors not used (dependency_class circular)" % unused])
    else:
        not_made.append(dict(output="components.tsv", missing_input="--anchors: positional anchors between the haplotypes (MS03); no component is called without them"))
    S.write("outputs_not_produced.tsv", not_made, ["output", "missing_input"])
    S.finish()
    print("clusters: %d (%s); loci: %d from %d clusters" % (len(cl), ", ".join("%s %d" % kv for kv in sorted(by_h.items())), len(loci), n_in))
    return 0


def cmd_compare(a):
    try:
        if a.record_coordinates not in BASES:
            raise FamilyError("--record-coordinates must be stated ('1-based closed' or '0-based half-open')")
        new_c = K.read_tsv(a.clusters)
        new_m = K.read_tsv(a.members)
        if a.record_members:
            rec = record_sets_long(a.record, a.record_members, a.record_coordinates, a.unit_col, a.hap_col, a.filter_col, a.filter_value)
        else:
            rec = record_sets(a.record, a.record_coordinates, a.unit_col, a.hap_col, a.members_col, a.member_sep, a.prefix_hap, a.filter_col, a.filter_value)
    except (FamilyError, KeyError) as e:
        return _fail(e)
    if a.unit_map:
        um = dict(x.split("=", 1) for x in a.unit_map)
        rec = {(um.get(u, u), h): v for (u, h), v in rec.items()}
    if a.units_of_new_call_only:
        keep = {c["unit_id"] for c in new_c}
        rec = {k: v for k, v in rec.items() if k[0] in keep}
    rows, s = compare(new_c, new_m, rec)
    S = Step(a.out, "compare-clusters", a.guard_config, True, [a.clusters, a.members, a.record] + ([a.record_members] if a.record_members else []))
    S.ask(sorted({m["copy_id"] for m in new_m}))
    summ = [dict(what=k, n=v) for k, v in sorted(s.items())]
    S.write("cluster_parity.tsv", rows, ["unit_id", "haplotype", "state", "new_cluster", "record_cluster", "n_members", "new_span", "record_span"],
            ["a cluster is equal when its member set and its span are the same; spans compared after conversion to 0-based half-open"])
    S.write("cluster_parity_summary.tsv", summ, ["what", "n"])
    S.finish()
    for r in summ:
        print("%s\t%d" % (r["what"], r["n"]))
    return 0 if s["only in the new call"] + s["only in the record"] + s["same members, other span"] == 0 else 1


def cmd_trees(a):
    if a.tree_folder or not a.b4_dir:
        from . import treefolder
        return treefolder.cmd_tree_folder(a)
    try:
        if not a.family:
            raise FamilyError("--b4-dir needs --family")
        cat, prov = read_catalogue(a.catalogue)
        rows, p, ver = tree_groups(cat, a.b4_dir, a.family, a.b4_coordinates)
    except FamilyError as e:
        return _fail(e)
    S = Step(a.out, "trees", a.guard_config, bool(prov.get("label_seeded")), [a.catalogue, p], dict(family=a.family, gfcgraph_version=ver))
    S.ask([r["copy_id"] for r in rows])
    note = ("groups under the author root rule (gfcgraph %s)" % ver) if scheme_is_author_rule(ver) else \
        ("CAUTION [METHOD NOT YET CORRECT] for the groups: gfcgraph %s is older than 0.7.6 (loss-aware roots as the primary set); read with hogweave_modules/rootrule.py" % (ver or "not recorded"))
    if not scheme_is_author_rule(ver):
        MT.caution("family trees", note)
    S.write("tree_groups.tsv", rows, TREE_COLS, ["trees are not built here (MS09): read from the given B4 folder; every catalogue copy has a row", note])
    S.finish()
    print("trees: %d copies, %d in a tree group" % (len(rows), sum(1 for r in rows if r["tree_group"])))
    return 0


def cmd_export(a):
    try:
        feats, links, xw, ann = export_tables(a.run_dir)
        prov = read_catalogue(os.path.join(a.run_dir, "catalogue.tsv"))[1]
    except FamilyError as e:
        return _fail(e)
    out = a.out or os.path.join(a.run_dir, "export")
    S = Step(out, "export", a.guard_config, bool(prov.get("label_seeded")), [os.path.join(a.run_dir, f) for f in sorted(os.listdir(a.run_dir)) if f.endswith(".tsv") and not f.startswith(("GUARD_", "MANIFEST_"))])
    S.ask([r["feature_id"].split(":", 1)[1] for r in ann])
    S.write("features.tsv", feats, K.FEATURE_COLS)
    S.write("links.tsv", links, K.LINK_COLS)
    S.write("crosswalk.tsv", xw, K.XWALK_COLS)
    S.write("feature_annotation.tsv", ann, ANNOT_COLS)
    S.finish()
    print("export: %d features, %d links" % (len(feats), len(links)))
    return 0


RUN_STEPS = ("catalogue|import-b4", "levels", "clusters", "trees", "export")


def cmd_run(a):
    """the chain from one JSON configuration; every step is the command above, started in this process"""
    with open(a.config, encoding="utf-8") as fh:
        cfg = json.load(fh)
    base = os.path.dirname(os.path.abspath(a.config))
    P = lambda x: x if not x or os.path.isabs(x) else os.path.normpath(os.path.join(base, x))
    out = os.path.abspath(a.out)
    os.makedirs(out, exist_ok=True)
    gc = a.guard_config or cfg.get("guard_config", "")
    gc = gc if gc in ("", "none") else P(gc)
    common = ["--out", out] + (["--guard-config", gc] if gc else [])
    seeded = ["--allow-label-seeded"] if cfg.get("allow_label_seeded") else []
    steps = []
    if cfg.get("import_b4"):
        b = cfg["import_b4"]
        steps.append(("import-b4", ["family", "import-b4", "--b4-dir", P(b["b4_dir"]), "--family", b["family"], "--b4-coordinates", b["b4_coordinates"]] + common))
        units = os.path.join(out, "units.tsv")
        lv = ["--level", "orthogroup=" + os.path.join(out, "level_orthogroup.tsv"), "--level", "hog=" + os.path.join(out, "level_hog.tsv")]
    else:
        units = P(cfg["units"])
        cmd = ["family", "catalogue", "--units", units, "--round", str(cfg.get("round", 0))] + seeded + common
        for m in cfg.get("models", []):
            cmd += ["--model", "%s=%s=%s" % (m["source"], m["haplotype"], P(m["gff3"]))]
        steps.append(("catalogue", cmd))
        lv = []
    for k, v in (cfg.get("levels") or {}).items():
        lv += ["--level", "%s=%s" % (k, P(v))]
    cat = os.path.join(out, "catalogue.tsv")
    steps.append(("levels", ["family", "levels", "--catalogue", cat] + lv + common))
    c = cfg.get("clusters", {})
    cmd = ["family", "clusters", "--catalogue", cat, "--gap", str(c.get("gap", 500000)), "--min-members", str(c.get("min_members", 3)),
           "--min-counts", c.get("min_counts", "distinct-intervals"),
           "--locus-merge-gap", str(c.get("locus_merge_gap", 0)), "--locus-clusters", c.get("locus_clusters", "all")] + common
    if c.get("exclude_intervals"):
        cmd += ["--exclude-intervals", P(c["exclude_intervals"])]
    if c.get("anchors"):
        cmd += ["--anchors", P(c["anchors"])]
    steps.append(("clusters", cmd))
    if cfg.get("trees"):
        t = cfg["trees"]
        if t.get("tree_folder"):
            cmd = ["family", "trees", "--catalogue", cat, "--tree-folder", P(t["tree_folder"]), "--leaf-map", P(t["leaf_map"]), "--species-tree", P(t["species_tree"]),
                   "--levels", t["levels"], "--scratch", P(t["scratch"])] + common
            for k in ("support", "tree_suffix"):
                if t.get(k):
                    cmd += ["--" + k.replace("_", "-"), t[k]]
            steps.append(("trees", cmd))
        else:
            steps.append(("trees", ["family", "trees", "--catalogue", cat, "--b4-dir", P(t["b4_dir"]), "--family", t["family"], "--b4-coordinates", t["b4_coordinates"]] + common))
    steps.append(("export", ["family", "export", "--run-dir", out] + (["--guard-config", gc] if gc else [])))
    from . import cli
    rec = []
    for name, argv in steps:
        t0 = time.time()
        rc = cli.main(argv)
        man = os.path.join(out if name != "export" else os.path.join(out, "export"), "GUARD_MANIFEST_%s.json" % name)
        mark = ""
        if os.path.isfile(man):
            with open(man, encoding="utf-8") as fh:
                mark = json.load(fh).get("mark", "")
        mr = MT.lookup("family", name)
        rec.append(dict(step=name, command="hogweave_cli.py " + " ".join(argv), exit_code=rc, seconds=round(time.time() - t0, 1), maturity=mr["maturity"], guard=mark,
                        manifest=os.path.basename(man)))
        if rc:
            break
    K.write_tsv(os.path.join(out, "RUN_RECORD.tsv"), rec, ["step", "command", "exit_code", "seconds", "maturity", "guard", "manifest"],
                K.provenance("family run", module="family", inputs=[a.config], parameters=dict(config_md5=md5(a.config))),
                ["one row per step; the run stops at the first step with a non-zero exit code"])
    print("run: %d of %d steps; last exit %s" % (len(rec), len(steps), rec[-1]["exit_code"] if rec else "none"))
    return rec[-1]["exit_code"] if rec else 1


def add_subparser(subparsers):
    p = subparsers.add_parser("family", help="family run for a declared unit table: catalogue -> levels -> clusters -> trees -> export (guarded)")
    sub = p.add_subparsers(dest="family_command")

    def common(x, out=True):
        if out:
            x.add_argument("--out", required=True)
        x.add_argument("--guard-config", default="", help="weave_guard.json (default: WEAVE_GUARD_CONFIG, then above the working and the output folder; 'none' = no guard)")
        x.add_argument("--allow-label-seeded", action="store_true", help="accept legacy_label / stored_unit rows (parity and regression only; every output is marked)")
        return x
    u = common(sub.add_parser("units", help="check a declared unit table (unit_id, copy_id, membership_basis)"))
    u.add_argument("--units", required=True)
    u.set_defaults(func=cmd_units)
    c = common(sub.add_parser("catalogue", help="copy catalogue: round 0 from model sources only; round >= 1 adds recovered intervals"))
    c.add_argument("--units", required=True)
    c.add_argument("--round", type=int, default=0)
    c.add_argument("--model", action="append", help="SOURCE=HAP=GFF3, in the order of preference (round 0)")
    c.add_argument("--id-prefix", action="append", help="prefix of the GFF3 ID that is not part of the record id (default gene-)")
    c.add_argument("--previous", default="", help="catalogue of the round before (round >= 1)")
    c.add_argument("--recovered", default="", help="recovered intervals with unit_id and query_set_id (round >= 1)")
    c.set_defaults(func=cmd_catalogue)
    b = common(sub.add_parser("import-b4", help="regression reader: a stored B4 run folder -> unit table, catalogue, level tables (label-seeded)"))
    b.add_argument("--b4-dir", required=True)
    b.add_argument("--family", required=True)
    b.add_argument("--b4-coordinates", default="", help="coordinate base of the B4 tables; must be stated ('1-based closed' for L08)")
    b.set_defaults(func=cmd_import_b4)
    lv = common(sub.add_parser("levels", help="orthogroup, HOG and network column per copy from long tables (copy_id, group)"))
    lv.add_argument("--catalogue", required=True)
    lv.add_argument("--level", action="append", help="LEVEL=PATH, LEVEL one of orthogroup, hog, network")
    lv.set_defaults(func=cmd_levels)
    k = common(sub.add_parser("clusters", help="clusters per unit (gap rule), loci (merged spans), components with anchors"))
    k.add_argument("--catalogue", required=True)
    k.add_argument("--units", default="", help="another unit table for the same catalogue (default: unit_ids of the catalogue)")
    k.add_argument("--gap", type=int, default=500000)
    k.add_argument("--min-members", type=int, default=3)
    k.add_argument("--min-counts", choices=list(MIN_COUNTS), default="distinct-intervals",
                   help="what --min-members counts: distinct intervals (default; two ids at identical coordinates are one position) or copy ids")
    k.add_argument("--exclude-intervals", default="", help="BED of excluded assembly intervals (0-based half-open by the format)")
    k.add_argument("--locus-merge-gap", type=int, default=0)
    k.add_argument("--locus-clusters", choices=["all", "largest"], default="all")
    k.add_argument("--locus-units-on-every-haplotype", action="store_true")
    k.add_argument("--locus-units", default="", help="table with a column unit_id: only the clusters of these units make loci")
    k.add_argument("--anchors", default="", help="anchor pairs copy_a, copy_b, evidence, dependency_class (MS03); circular anchors are not used")
    k.add_argument("--min-anchors", type=int, default=1)
    k.set_defaults(func=cmd_clusters)
    q = common(sub.add_parser("compare-clusters", help="parity of a cluster call with a table of record (member sets and spans)"))
    q.add_argument("--clusters", required=True)
    q.add_argument("--members", required=True)
    q.add_argument("--record", required=True, help="record cluster table (wide: members in one column; long: with --record-members)")
    q.add_argument("--record-members", default="", help="cluster_members table of the record (long layout)")
    q.add_argument("--record-coordinates", default="", help="coordinate base of the record; must be stated")
    q.add_argument("--unit-col", default="unit_id")
    q.add_argument("--hap-col", default="haplotype")
    q.add_argument("--members-col", default="members")
    q.add_argument("--member-sep", default=";")
    q.add_argument("--prefix-hap", action="store_true", help="record members are record ids: prefix them with <Hap>:")
    q.add_argument("--filter-col", default="")
    q.add_argument("--filter-value", default="")
    q.add_argument("--unit-map", action="append", help="RECORD_UNIT=UNIT")
    q.add_argument("--units-of-new-call-only", action="store_true", help="compare only the units that the new call holds (a record of several families)")
    q.set_defaults(func=cmd_compare)
    t = common(sub.add_parser("trees", help="tree groups of every catalogue copy from a GIVEN tree folder + leaf map, or from a B4 folder (trees are not built here)"))
    t.add_argument("--catalogue", required=True)
    t.add_argument("--b4-dir", default="", help="B4 run folder (with --family); or give --tree-folder")
    t.add_argument("--family", default="")
    t.add_argument("--b4-coordinates", default="")
    from . import treefolder
    treefolder.add_arguments(t)
    t.set_defaults(func=cmd_trees)
    e = common(sub.add_parser("export", help="contract tables (features, links, crosswalk, feature annotation) of a family run folder"), out=False)
    e.add_argument("--run-dir", required=True)
    e.add_argument("--out", default="", help="default <run-dir>/export")
    e.set_defaults(func=cmd_export)
    r = common(sub.add_parser("run", help="the whole chain from a JSON configuration; RUN_RECORD.tsv"))
    r.add_argument("--config", required=True)
    r.set_defaults(func=cmd_run)
    p.set_defaults(func=lambda a: (p.print_help() or 2))
    for x in (u, c, b, lv, k, q, t, e, r):
        x.set_defaults(guarded_by_step=True)
    # commands ported from lane code (WL142 MS25): each module adds its subcommands with the same common options and the same guard
    from . import subfamily as SF
    for mod in PORTED_MODULES(SF):
        mod.add_commands(sub, common)
    return p


def PORTED_MODULES(*first):
    """the modules of the ported family commands, in the order of the port ledger"""
    import importlib
    out = list(first)
    for n in ("repertoire", "dupages", "imbalance", "rankclusters", "correspondence", "locuspairs", "signtest", "archcompare", "subsettrees", "dupmodes", "treefigure", "mobile"):
        try:
            out.append(importlib.import_module("." + n, __package__))
        except ModuleNotFoundError as e:
            if e.name != "%s.%s" % (__package__, n):
                raise
    return out


def selftest():
    from .plugin import check_row
    kk = "external known answer"
    m = [dict(copy_id="G:a", contig="c", start0=0, end=10), dict(copy_id="G:b", contig="c", start0=500_010, end=500_020),
         dict(copy_id="G:c", contig="c", start0=1_000_021, end=1_000_030)]
    runs = gap_runs(m, 500_000)
    _, bad, _ = check_units([dict(unit_id="U1", copy_id="G:a", membership_basis="legacy_label:GFC001")])
    return [check_row("gap of exactly 500 kb joins, 500 001 bp splits (planted)", kk, [2, 1], [len(r) for r in runs]),
            check_row("label basis refused without --allow-label-seeded (planted)", kk, 1, len(bad))]
