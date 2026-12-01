"""L1: one ordered, signed unit path per physical cluster (extension of the W37 pilot path schema, `w37_lib.UNIT_COLUMNS`).

unit kinds
  member             a gene of the cluster's member list (is_core = True). Membership is taken from the cluster table as given.
  other_gene         an annotated protein-coding gene inside the span that is not a member ("intervening gene")
  pseudogene_record  a pseudogene record inside the span: an UNCERTAIN gene; listed, never counted as an interruption in the
                     primary features (annotation-sensitivity variant counts it)
  assembly_gap       a run of N inside the span: flagged; a missing annotation next to a gap is not an interruption

Coordinates: start0 0-based, end exclusive. signed_dist_to_prev_bp = start0 - end of the previous unit (negative = overlap).
Whole-locus reversal: `reverse_units` mirrors the coordinates and flips every strand; relative orientations are kept."""
import bisect
import math
from collections import Counter

from . import w37_lib as W
from .inputs import overlaps

EXTRA_COLUMNS = ["cluster_id", "family_id", "gene_id", "signed_dist_to_prev_bp", "rel_location", "biotype",
                 "annotation_source", "flags", "other_family_id"]
PATH_COLUMNS = W.UNIT_COLUMNS + EXTRA_COLUMNS
DISRUPTED_WORDS = ("frameshift", "stop_codon_gain", "start_lost", "stop_lost", "stop_codon_loss", "truncat", "inframe_stop", "no_protein")


def finish_path(units):
    """order, strand relative to the majority strand of the members (by bp; W37 rule), distances, relative location"""
    units.sort(key=lambda u: (u["start0"], u["end"], u.get("gene_id", "")))
    bp = Counter()
    for u in units:
        if u["is_core"] and u["strand_chrom"] in ("+", "-"):
            bp[u["strand_chrom"]] += u["length_bp"]
    major = "+" if bp["+"] >= bp["-"] else "-"
    lo = min(u["start0"] for u in units) if units else 0
    hi = max(u["end"] for u in units) if units else 0
    prev_end = run_end = None
    for i, u in enumerate(units, 1):
        u["order"] = i
        u["strand_rel"] = ("+" if u["strand_chrom"] == major else "-") if u["strand_chrom"] in ("+", "-") else "."
        u["gap_to_prev_bp"] = 0 if run_end is None else max(0, u["start0"] - run_end)
        u["signed_dist_to_prev_bp"] = float("nan") if prev_end is None else u["start0"] - prev_end
        u["rel_location"] = round(((u["start0"] + u["end"]) / 2 - lo) / (hi - lo), 4) if hi > lo else 0.5
        prev_end = u["end"]
        run_end = u["end"] if run_end is None else max(run_end, u["end"])
    return units


def _unit(cluster, kind, core, gene_id, start0, end, strand, **kw):
    u = {c: "" for c in PATH_COLUMNS}
    u.update(path_id=cluster["cluster_id"], cluster_id=cluster["cluster_id"], family_id=cluster["family_id"],
             substrate="gene_family_cluster", haplotype=cluster["hap"], locus_name=cluster.get("family_name", ""),
             source_locus_id=f'{cluster["chrom"]}:{cluster["start0"] + 1}-{cluster["end"]}', chrom=cluster["chrom"], order=0,
             unit_kind=kind, is_core=core, label_path="", label_alt="", label_source="", start0=int(start0), end=int(end),
             length_bp=int(end) - int(start0), strand_chrom=strand if strand in ("+", "-") else ".", strand_rel=".",
             gap_to_prev_bp=0, divergence_to_class_ref=float("nan"), divergence_source="none", gene_id=gene_id, flags="",
             copy_category={"member": "annotated_member", "other_gene": "not_family", "pseudogene_record": "pseudogene_record",
                            "assembly_gap": "not_core"}[kind])
    u.update(kw)
    return u


class GeneIndex:
    """genes of one haplotype: by id and by chromosome position"""

    def __init__(self, genes):
        self.by_id = {r["gene_id"]: r for r in genes.to_dict("records")}
        self.by_chrom = {}
        for r in self.by_id.values():
            self.by_chrom.setdefault(r["chrom"], []).append((r["start0"], r["end"], r["gene_id"]))
        for v in self.by_chrom.values():
            v.sort()
        self.starts = {c: [x[0] for x in v] for c, v in self.by_chrom.items()}

    def inside(self, chrom, start0, end):
        v = self.by_chrom.get(chrom, [])
        i = bisect.bisect_left(self.starts.get(chrom, []), start0)
        out = []
        while i < len(v) and v[i][0] < end:
            if v[i][1] <= end:
                out.append(v[i][2])
            i += 1
        return out


def build_cluster_path(cluster, gidx, gaps, excluded, family_of_gene=None, protein_flags=None):
    """-> (units, qc dict). cluster: dict with the STD_COLS; gidx: GeneIndex of its haplotype; gaps / excluded: {chrom: [(s, e, name)]}"""
    family_of_gene = family_of_gene or {}
    protein_flags = protein_flags or {}
    members = list(dict.fromkeys(cluster["members"]))
    found = [g for g in members if g in gidx.by_id and gidx.by_id[g]["chrom"] == cluster["chrom"]]
    missing = [g for g in members if g not in found]
    lo, hi = int(cluster["start0"]), int(cluster["end"])
    if found:
        lo = min(lo, min(gidx.by_id[g]["start0"] for g in found))
        hi = max(hi, max(gidx.by_id[g]["end"] for g in found))
    mset = set(found)
    units = []
    for g in dict.fromkeys(found + gidx.inside(cluster["chrom"], lo, hi)):
        r = gidx.by_id[g]
        fl = []
        if r["extra_copy"]:
            fl.append("extra_copy_of_reference_gene")
        if any(w in r["mutation"] for w in DISRUPTED_WORDS):
            fl.append("model_differs_from_reference:" + r["mutation"])
        if protein_flags.get(g):
            fl.append(protein_flags[g])
        if g in mset:
            kind, core = "member", True
        elif r["biotype"] == "pseudogene":
            kind, core = "pseudogene_record", False
            fl.append("uncertain_gene")
        else:
            kind, core = "other_gene", False
        of = sorted(f for f in family_of_gene.get(g, ()) if f != cluster["family_id"])
        units.append(_unit(cluster, kind, core, g, r["start0"], r["end"], r["strand"], biotype=r["biotype"],
                           annotation_source=r["annotation_source"], flags=";".join(fl), other_family_id=";".join(of),
                           detail=f'gene={g};desc={r["description"]}'))
    gap_hits = overlaps(gaps.get(cluster["chrom"], []), lo, hi)
    for s, e, _ in gap_hits:
        units.append(_unit(cluster, "assembly_gap", False, "", s, e, ".", biotype="gap", flags="assembly_gap", label_path="GAP"))
    finish_path(units)
    # a gene next to an assembly gap has an uncertain neighbourhood
    for i, u in enumerate(units):
        if u["unit_kind"] == "assembly_gap":
            for j in (i - 1, i + 1):
                if 0 <= j < len(units) and units[j]["unit_kind"] != "assembly_gap":
                    units[j]["flags"] = ";".join(x for x in (units[j]["flags"], "next_to_assembly_gap") if x)
    exc = overlaps(excluded.get(cluster["chrom"], []), lo, hi)
    gap_bp = sum(e - s for s, e, _ in gap_hits)
    qc = dict(cluster_id=cluster["cluster_id"], span_start0=lo, span_end=hi, span_bp=hi - lo, gap_bp=gap_bp,
              callable_span_bp=hi - lo - gap_bp, n_assembly_gaps=len(gap_hits), n_members_listed=len(members),
              n_members_found=len(found), members_not_found=";".join(missing),
              n_other_genes=sum(u["unit_kind"] == "other_gene" for u in units),
              n_pseudogene_records=sum(u["unit_kind"] == "pseudogene_record" for u in units),
              excluded_interval=";".join(n or "excluded" for _, _, n in exc),
              excluded_bp=sum(e - s for s, e, _ in exc),
              flags=";".join(x for x in ("members_not_found" if missing else "", "assembly_gap_inside" if gap_hits else "",
                                         "excluded_assembly_interval" if exc else "",
                                         "span_widened_to_members" if (lo, hi) != (int(cluster["start0"]), int(cluster["end"])) else "") if x))
    return units, qc


def reverse_units(units):
    """whole-locus reverse complement: order reversed, coordinates mirrored, every strand flipped"""
    lo = min(u["start0"] for u in units)
    hi = max(u["end"] for u in units)
    out = []
    for u in units:
        v = dict(u)
        v["start0"], v["end"] = lo + (hi - u["end"]), lo + (hi - u["start0"])
        v["strand_chrom"] = {"+": "-", "-": "+"}.get(u["strand_chrom"], ".")
        out.append(v)
    return finish_path(out)


def members(units):
    return [u for u in units if u["is_core"]]


def signed_tokens(units, labels=None):
    """signed class path of the member genes in coordinate order, e.g. ['A+', 'A+', 'B-']; sign = chromosome strand.
    labels: {gene_id: class label}; None = the label_path already on the units"""
    out = []
    for u in members(units):
        lab = labels.get(u["gene_id"], "?") if labels is not None else u["label_path"]
        out.append(f'{lab}{u["strand_chrom"] if u["strand_chrom"] in ("+", "-") else "."}')
    return out


def flip(tok):
    return tok[:-1] + {"+": "-", "-": "+"}.get(tok[-1], tok[-1])


def revcomp(tokens):
    """the same locus read from the other end: order reversed and every sign inverted"""
    return [flip(t) for t in reversed(tokens)]


def canonical(tokens):
    """orientation-independent form of a signed path: the lexicographically smaller of the path and its reverse complement"""
    r = revcomp(tokens)
    return tokens if tokens <= r else r


def unsigned(tokens):
    return [t[:-1] for t in tokens]


def with_labels(units, labels):
    """copy of the units with label_path = class label of the members (W37 functions read label_path)"""
    out = []
    for u in units:
        v = dict(u)
        if u["is_core"]:
            v["label_path"] = labels.get(u["gene_id"], "?")
        elif u["unit_kind"] != "assembly_gap":
            v["label_path"] = u["unit_kind"]
        out.append(v)
    return out


def path_string(units, labels=None, with_others=True, max_units=None):
    """readable signed path; other genes 'x', pseudogene records 'p', assembly gaps '|N|'"""
    out = []
    for u in units[:max_units]:
        if u["is_core"]:
            lab = labels.get(u["gene_id"], "?") if labels is not None else u["label_path"]
            out.append(f'{lab}{u["strand_chrom"]}')
        elif with_others:
            out.append({"other_gene": "x", "pseudogene_record": "p", "assembly_gap": "|N|"}[u["unit_kind"]])
    return " ".join(out)


def nan(x):
    return isinstance(x, float) and math.isnan(x)
