"""Evidence loaders. One EvidenceRecord = one source record with its ORIGINAL coordinates (1-based, inclusive).
Loaders only parse; they decide nothing about copies.

kinds: gene_model (transferred annotation, e.g. LiftOn), pseudogene_record, de_novo_model (e.g. BRAKER3),
       protein_alignment (e.g. miniprot), candidate (row of an existing candidate / member table)
"""
import gzip, re
from dataclasses import dataclass, field
from .model import norm_id, read_tsv


@dataclass
class EvidenceRecord:
    source: str
    source_id: str
    hap: str
    chrom: str
    start: int
    end: int
    strand: str = "."
    kind: str = "candidate"
    parent: str = ""            # gene id that groups isoforms of one source; "" = none
    target: str = ""            # aligned protein, for alignments
    tstart: int = 0
    tend: int = 0
    blocks: list = field(default_factory=list)   # CDS blocks [(start, end)], may be empty
    attrs: dict = field(default_factory=dict)
    labels: list = field(default_factory=list)   # [(label_id, rule)] carried by candidate rows


def _open(path):
    return gzip.open(path, "rt", encoding="utf-8") if str(path).endswith(".gz") else open(path, encoding="utf-8")


def _lines(path):
    with _open(path) as f:
        yield from f


def _attrs(col9):
    d = {}
    for part in col9.strip().strip(";").split(";"):
        part = part.strip()
        if not part:
            continue
        if "=" in part:
            k, v = part.split("=", 1)
        elif " " in part:                      # GTF style: key "value"
            k, v = part.split(" ", 1); v = v.strip('"')
        else:
            continue
        d[k.strip()] = v.strip()
    return d


def load_gff_models(path, hap, source, kind="gene_model", gene_types=("gene", "pseudogene"),
                    tx_types=("mRNA", "transcript"), cds_types=("CDS",), keep_attrs=()):
    """Gene models from GFF3 (LiftOn, BRAKER3 gff3, AUGUSTUS 'output_gff'). One record per transcript, parent = gene id,
    CDS blocks attached. A gene without a transcript line gives one record for the gene itself (pseudogene records)."""
    genes, tx, cds, order = {}, {}, {}, []
    for line in _lines(path):
        if line.startswith("#") or not line.strip():
            continue
        c = line.rstrip("\n").split("\t")
        if len(c) < 9:
            continue
        a = _attrs(c[8]); ft = c[2]
        if ft in gene_types:
            gid = norm_id(a.get("ID", a.get("gene_id", "")))
            genes[gid] = dict(chrom=c[0], start=int(c[3]), end=int(c[4]), strand=c[6],
                              attrs={k: a[k] for k in ("description", "gene_biotype", "Name") if k in a}); order.append(gid)
        elif ft in tx_types:
            tid = a.get("ID", a.get("transcript_id", "")); par = norm_id(a.get("Parent", a.get("gene_id", "")))
            keep = {k: a[k] for k in ("mutation", "protein_identity", "dna_identity", "product") + tuple(keep_attrs) if k in a}
            tx[tid] = dict(chrom=c[0], start=int(c[3]), end=int(c[4]), strand=c[6], parent=par, attrs=keep)
        elif ft in cds_types:
            for par in a.get("Parent", a.get("transcript_id", "")).split(","):
                cds.setdefault(par, []).append((int(c[3]), int(c[4])))
    recs, with_tx = [], set()
    for tid in sorted(tx):
        t = tx[tid]; with_tx.add(t["parent"]); at = dict(genes.get(t["parent"], {}).get("attrs", {})); at.update(t["attrs"])
        recs.append(EvidenceRecord(source, norm_id(tid), hap, t["chrom"], t["start"], t["end"], t["strand"], kind,
                                   parent=t["parent"], blocks=sorted(cds.get(tid, [])), attrs=at))
    for gid in order:
        if gid not in with_tx:
            g = genes[gid]
            recs.append(EvidenceRecord(source, gid, hap, g["chrom"], g["start"], g["end"], g["strand"], kind,
                                       parent=gid, attrs=dict(g["attrs"])))
    return recs


def load_miniprot_gff(path, hap, source="miniprot"):
    """miniprot --gff output: mRNA lines with Target=<protein> <start> <end>; '##PAF' lines give the protein length."""
    recs, cds, qlen = [], {}, None
    for line in _lines(path):
        if line.startswith("##PAF"):
            p = line.split("\t"); qlen = int(p[2]) if len(p) > 2 and p[2].isdigit() else None
            continue
        if line.startswith("#") or not line.strip():
            continue
        c = line.rstrip("\n").split("\t")
        if len(c) < 9:
            continue
        a = _attrs(c[8])
        if c[2] == "CDS":
            cds.setdefault(a.get("Parent", ""), []).append((int(c[3]), int(c[4])))
        elif c[2] == "mRNA":
            m = re.match(r"(\S+) (\d+) (\d+)", a.get("Target", "")); tg, ts, te = (m.group(1), int(m.group(2)), int(m.group(3))) if m else ("", 0, 0)
            at = {"identity": a.get("Identity", ""), "rank": a.get("Rank", ""), "frameshift": "Frameshift" in a,
                  "stop_codon_tag": "StopCodon" in a, "target_len": qlen or ""}
            recs.append(EvidenceRecord(source, a.get("ID", f"{c[0]}:{c[3]}-{c[4]}"), hap, c[0], int(c[3]), int(c[4]), c[6],
                                       "protein_alignment", target=norm_id(tg), tstart=ts, tend=te, attrs=at))
    for r in recs:
        r.blocks = sorted(cds.get(r.source_id, []))
    return recs


# column names accepted by the candidate / member table loader (first match wins); covers the layouts of
# W38_members_final (label, gfc_id, hap, chrom, start, end, gene_ids, routes, copy_class, orf_status, W33_copy_id) and of the
# W33 copy crosswalk (gene_id, gfc_id, hap, chrom, start, end, strand, copy_class, copy_status, membership_rule, R6_copy_id)
CAND_COLS = {"hap": ["hap"], "chrom": ["chrom"], "start": ["start"], "end": ["end"], "strand": ["strand"],
             "label": ["gfc_id", "label_id", "label"], "gene": ["gene_id", "gene_ids", "gid"],
             "rule": ["membership_rule", "routes", "rule"], "copy_class": ["copy_class"],
             "integrity": ["orf_status", "copy_status", "integrity"], "prior_id": ["W33_copy_id", "R6_copy_id", "prior_copy_id"],
             "n_routes": ["n_routes"], "id": ["candidate_id", "row_id"]}


def load_candidates_tsv(path, source="candidate", colmap=None):
    """Existing candidate / member rows as evidence. Every row keeps its coordinates and its label; rows are merged with the
    annotation records by the copy builder like any other evidence (a row never creates a second copy of an annotated gene)."""
    rows = read_tsv(path); recs = []
    if not rows:
        return recs
    cm = {}
    for k, opts in CAND_COLS.items():
        opts = [colmap[k]] if colmap and k in colmap else opts
        cm[k] = next((o for o in opts if o in rows[0]), None)
    for k in ("hap", "chrom", "start", "end"):
        if cm[k] is None:
            raise ValueError(f"{path}: no column for '{k}'")
    seen = {}
    for r in rows:
        g = lambda k: (r.get(cm[k], "") if cm[k] else "").strip()
        base = g("id") or f"{g('chrom')}:{g('start')}-{g('end')}"
        lab = g("label")
        sid = f"{base}|{lab}" if lab else base
        seen[sid] = seen.get(sid, 0) + 1
        if seen[sid] > 1:
            sid = f"{sid}#{seen[sid]}"
        at = {k: g(k) for k in ("copy_class", "integrity", "prior_id", "n_routes", "gene") if g(k)}
        recs.append(EvidenceRecord(source, sid, g("hap"), g("chrom"), int(g("start")), int(g("end")), g("strand") or ".",
                                   "candidate", attrs=at, labels=[(lab, g("rule") or source)] if lab else []))
    return recs


def load_bed(path):
    """BED (0-based, half-open) -> [(chrom, start_1based, end_inclusive, name)]"""
    out = []
    for line in _lines(path):
        if line.startswith(("#", "track", "browser")) or not line.strip():
            continue
        c = line.rstrip("\n").split("\t")
        out.append((c[0], int(c[1]) + 1, int(c[2]), c[3] if len(c) > 3 else f"{c[0]}:{c[1]}-{c[2]}"))
    return out
