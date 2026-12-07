"""Model transcript of a gene, and the copy - gene - transcript crosswalk.

RULE (one rule for every gene; the rule of lane WL71, module genearch.choose_transcript, which is the rule of Extended Data
Fig. 19): among the transcripts of the gene that carry exon or CDS lines,
    1. the longest CDS (bp of the MERGED CDS segments),
    2. then the longest exon sum (bp of the MERGED exons; exons that touch with no gap are one exon),
    3. then the smallest transcript id (string order).
A gene without a transcript line falls back to its exon lines ("<gene>:exons"), then to its span ("<gene>:span"); the column
`model_source` says which. Non-coding transcripts stay candidates with a CDS of 0 bp.

The rule used by the NLR follow-up scripts of hogweave 0.2.1 (followup/p5_domains_structure.py, model_tx) is another rule:
longest CDS as the sum of the RAW CDS segments, ties to the lowest transcript id, no model when no transcript has a CDS.
`other_rule_transcript` gives that reading beside the model, so that the genes where the two rules differ are listed, not hidden.

Counting rule (repertoire work line of 6 Dec 2026): one physical copy is counted once whatever its number of transcripts; the
transcripts stay distinct rows of the crosswalk. Coordinates read from GFF3 (1-based closed) are converted to 0-based half-open."""
import os

from . import NAME, VERSION, CONTRACT
from . import contract as K
from . import maturity as MT

LEVELS_WRITTEN = ["copy", "gene"]
RULE = "longest CDS (merged), then longest exon sum (merged), then smallest transcript id"
GENE_TYPES = ("gene", "pseudogene", "ncRNA_gene", "transposable_element_gene")
MODEL_COLS = ["copy_id", "gene_id", "haplotype", "contig", "start0", "end", "strand", "n_transcripts", "model_transcript", "model_source",
              "decided_by", "cds_bp", "exon_bp", "n_exons", "other_rule_transcript", "rules_agree", "rule"]
XWALK_COLS = ["copy_id", "gene_id", "transcript_id", "is_model_transcript", "cds_bp", "exon_bp", "n_exons", "n_cds_segments"]


def merge(intervals):
    """0-based half-open intervals -> merged, sorted; intervals that touch (end == next start) are one interval"""
    out = []
    for s, e in sorted(intervals):
        if out and s <= out[-1][1]:
            out[-1][1] = max(out[-1][1], e)
        else:
            out.append([s, e])
    return [tuple(x) for x in out]


def bp(intervals):
    return sum(e - s for s, e in intervals)


def choose_transcript(cands):
    """cands: list of (transcript_id, cds_bp, exon_bp) -> transcript id by the rule"""
    if not cands:
        raise ValueError("no candidate transcript")
    return sorted(cands, key=lambda x: (-x[1], -x[2], x[0]))[0][0]


def decided_by(cands, chosen):
    """which step of the rule separated the chosen transcript from the others"""
    if len(cands) == 1:
        return "single transcript"
    c = {t: (cb, eb) for t, cb, eb in cands}
    top_cds = [t for t in c if c[t][0] == c[chosen][0]]
    if len(top_cds) == 1:
        return "longest CDS"
    if len([t for t in top_cds if c[t][1] == c[chosen][1]]) == 1:
        return "longest exon sum"
    return "smallest transcript id"


def other_rule(tx):
    """the rule of hogweave 0.2.1 followup model_tx: longest RAW CDS sum, ties to the lowest id; '' when no transcript has a CDS"""
    best = None
    for t in sorted(tx):
        n = sum(e - s for s, e in tx[t]["cds"])
        if n and (best is None or n > best[0]):
            best = (n, t)
    return best[1] if best else ""


def _attrs(col9):
    d = {}
    for kv in col9.strip().split(";"):
        if "=" in kv:
            k, v = kv.split("=", 1)
            d[k.strip()] = v.strip()
    return d


def read_gff3(path, gene_types=GENE_TYPES):
    """-> {gene_id: dict(contig, start0, end, strand, type, tx={transcript_id: dict(exons=[(s0, e)], cds=[(s0, e)])}, gene_exons=[...])}"""
    genes, parent_of_tx, pending = {}, {}, []
    with open(path, encoding="utf-8") as fh:
        for line in fh:
            if not line.strip() or line.startswith("#"):
                continue
            f = line.rstrip("\r\n").split("\t")
            if len(f) < 9:
                continue
            a = _attrs(f[8])
            s0, e = K.from_1based_closed(f[3], f[4])
            if f[2] in gene_types and a.get("ID"):
                genes[a["ID"]] = dict(contig=f[0], start0=s0, end=e, strand=f[6], type=f[2], tx={}, gene_exons=[])
            elif f[2] in ("exon", "CDS"):
                for par in a.get("Parent", "").split(","):
                    if par:
                        pending.append((par, f[2], s0, e))
            elif a.get("ID") and a.get("Parent"):
                parent_of_tx[a["ID"]] = a["Parent"].split(",")[0]
    for tid, gid in parent_of_tx.items():
        if gid in genes:
            genes[gid]["tx"].setdefault(tid, dict(exons=[], cds=[]))
    for par, typ, s0, e in pending:
        gid = parent_of_tx.get(par)
        if gid in genes:
            genes[gid]["tx"][par]["exons" if typ == "exon" else "cds"].append((s0, e))
        elif par in genes and typ == "exon":
            genes[par]["gene_exons"].append((s0, e))
    return genes


def model_of_gene(gid, g):
    """-> dict(model_transcript, model_source, decided_by, cds_bp, exon_bp, n_exons, n_transcripts, other_rule_transcript)"""
    cand = {t: d for t, d in g["tx"].items() if d["exons"] or d["cds"]}
    if cand:
        tri = [(t, bp(merge(d["cds"])), bp(merge(d["exons"] or d["cds"]))) for t, d in cand.items()]
        t = choose_transcript(tri)
        ex = merge(cand[t]["exons"] or cand[t]["cds"])
        return dict(model_transcript=t, model_source="transcript", decided_by=decided_by(tri, t), cds_bp=bp(merge(cand[t]["cds"])), exon_bp=bp(ex),
                    n_exons=len(ex), n_transcripts=len(cand), other_rule_transcript=other_rule(cand))
    if g["gene_exons"]:
        ex = merge(g["gene_exons"])
        return dict(model_transcript=gid + ":exons", model_source="exon lines of the gene (no transcript line)", decided_by="fallback", cds_bp=0, exon_bp=bp(ex),
                    n_exons=len(ex), n_transcripts=0, other_rule_transcript="")
    return dict(model_transcript=gid + ":span", model_source="span of the gene (no transcript and no exon line)", decided_by="fallback", cds_bp=0,
                exon_bp=g["end"] - g["start0"], n_exons=1, n_transcripts=0, other_rule_transcript="")


def tables(genes, haplotype="", copy_of=None):
    """-> (model rows, crosswalk rows). copy id = '<haplotype>:<gene id>' (the copy id of the HOGweave catalogue) unless copy_of is given.
    One row per gene in the model table: a copy is counted once; the crosswalk keeps every transcript."""
    copy_of = copy_of or (lambda gid: ("%s:%s" % (haplotype, gid)) if haplotype else gid)
    mrows, xrows = [], []
    for gid in sorted(genes):
        g = genes[gid]
        m = model_of_gene(gid, g)
        agree = "not assessed: no transcript with a CDS" if not m["other_rule_transcript"] else "yes" if m["other_rule_transcript"] == m["model_transcript"] else "no"
        mrows.append(dict(m, copy_id=copy_of(gid), gene_id=gid, haplotype=haplotype, contig=g["contig"], start0=g["start0"], end=g["end"], strand=g["strand"],
                          rules_agree=agree, rule=RULE))
        for t in sorted(g["tx"]):
            d = g["tx"][t]
            if not (d["exons"] or d["cds"]):
                continue
            ex = merge(d["exons"] or d["cds"])
            xrows.append(dict(copy_id=copy_of(gid), gene_id=gid, transcript_id=t, is_model_transcript="yes" if t == m["model_transcript"] else "no",
                              cds_bp=bp(merge(d["cds"])), exon_bp=bp(ex), n_exons=len(ex), n_cds_segments=len(merge(d["cds"]))))
    return mrows, xrows


def cmd_model(a):
    MT.announce("transcripts", "model")
    W = MT.Writer(a.out, MT.lookup("transcripts", "model"))
    genes = read_gff3(a.gff)
    mrows, xrows = tables(genes, a.haplotype)
    prov = K.provenance("model transcript per gene", module="transcripts", inputs=[a.gff], parameters=dict(rule=RULE, haplotype=a.haplotype))
    n1 = W(os.path.join(a.out, "model_transcripts.tsv"), mrows, MODEL_COLS, prov,
                     ["one row per gene = one physical copy; coordinates 0-based half-open; rule: " + RULE,
                      "other_rule_transcript = longest raw CDS sum, ties to the lowest id (hogweave 0.2.1 followup); rules_agree = no lists the genes where the two rules name another transcript"])
    n2 = W(os.path.join(a.out, "copy_transcript_crosswalk.tsv"), xrows, XWALK_COLS, prov,
                     ["one row per transcript with exon or CDS lines; a copy with several transcripts stays ONE copy in every copy count"])
    W.finish(prov)
    dis = sum(r["rules_agree"] == "no" for r in mrows)
    print("genes %d; transcripts %d; genes where the two rules name another transcript: %d" % (n1, n2, dis))
    return 0


def add_subparser(subparsers):
    p = subparsers.add_parser("transcripts", help="model transcript per gene and the copy - transcript crosswalk")
    sub = p.add_subparsers(dest="tx_command")
    m = sub.add_parser("model", help="GFF3 -> model_transcripts.tsv + copy_transcript_crosswalk.tsv")
    m.add_argument("--gff", required=True)
    m.add_argument("--out", required=True)
    m.add_argument("--haplotype", default="", help="haplotype name of the copy ids (Gar, Mac, ...)")
    m.set_defaults(func=cmd_model)
    p.set_defaults(func=lambda a: (p.print_help() or 2))
    return p


def selftest():
    from .plugin import check_row
    k = "external known answer"
    return [check_row("transcript rule: longest CDS first (planted)", k, "b", choose_transcript([("b", 900, 1500), ("a", 600, 3000)])),
            check_row("transcript rule: then longest exon sum, then smallest id (planted)", k, "b", choose_transcript([("b", 900, 1500), ("a", 900, 1400), ("c", 900, 1500)])),
            check_row("transcript rule: exons that touch are one exon (planted)", k, 1, len(merge([(0, 10), (10, 20)])))]
