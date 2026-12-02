"""Lane L104 fix round after the verifier (VERIFIER\\VERDICT_2026-12-02.tsv, C1-C7): helpers of the export / figures / checks."""
import collections
import json
import os
import re

import l104_paths as L

NOCLASS_TOK = re.compile(r"\bu[A-Z]+(?=[+\-.])")
NESTED = {"TRIM-G06": {"LOC128541170": "copy of record, not a unit member (nested record: the unit member Gar:wl06_h1:C_gar_LG02:5526365-5530296:+ lies inside it)"}}
LOCUS = {"TRIM-G06": ("Gar", "C_gar_LG02", 3770000, 5570000), "TRIM-M13": ("Mac", "C_mac_LG08", 40850000, 42050000)}
KIND = {"single_gene_run": "run of one class", "multigene_unit_tandem": "module", "repeated_block_dispersed": "repeated block", "inverted_repeat_block": "inverted repeat", "alternating_two_tokens": "alternation of two classes"}


def extra():
    with open(os.path.join(L.RUN, "fixround_extra_L104.json"), encoding="utf-8") as fh:
        return json.load(fh)


def class_definition(x):
    p = x["unit_pools"]
    return ("sequence classes: local protein alignment (Smith-Waterman, BLOSUM62, gap open 11 / extend 1), a pair passes at identity >= 0.7 (identical / alignment columns) AND coverage of the longer protein >= 0.5; "
            "complete linkage (every pair of a class passes); pool = the member copies of ONE family unit over both haplotypes: TRIM %d copies (%d with a protein) of its 38 unit clusters, C-type lectin %d copies (%d with a protein) of its 43 unit clusters; "
            "class letters are local to the pool. ANOTHER POOL GIVES OTHER CLASSES (pool = TRIM-G06 alone: %d classes, largest %d, against %d and %d in the unit pool; TRIM-M13 alone: %d, largest %d, against %d and %d); "
            "the within-cluster-pool counts of every cluster are in the l104__classes_within_cluster_pool columns {definition}"
            % (p["TRIM"]["copies"], p["TRIM"]["with_protein"], p["CTL"]["copies"], p["CTL"]["with_protein"],
               x["cluster_pool"]["TRIM-G06"]["classes_cluster_pool"], x["cluster_pool"]["TRIM-G06"]["largest_class_cluster_pool"], x["cluster_pool"]["TRIM-G06"]["classes_unit_pool"], x["cluster_pool"]["TRIM-G06"]["largest_class_unit_pool"],
               x["cluster_pool"]["TRIM-M13"]["classes_cluster_pool"], x["cluster_pool"]["TRIM-M13"]["largest_class_cluster_pool"], x["cluster_pool"]["TRIM-M13"]["classes_unit_pool"], x["cluster_pool"]["TRIM-M13"]["largest_class_unit_pool"]))


MODULE_RULE = ("order tests: 199 draws, seed 20261130, nominal alpha 0.01 (smallest possible P 0.005); 'called' is gfcarch's nominal call WITHOUT multiplicity correction and is written 'candidate'; "
               "module_q_BH = Benjamini-Hochberg q over the %d order-tested rows of this run at the display cut-off; no row of the run reaches q <= 0.05: no call is presented as supported")


def bh(rows):
    """Benjamini-Hochberg over every module-table row with an order P -> ({module_id: q}, number of tests)"""
    t = sorted(((float(r["order_p"]), r["module_id"]) for r in rows if r.get("order_p", "") not in ("", "nan")))
    n = len(t)
    q, prev = {}, 1.0
    for i in range(n - 1, -1, -1):
        prev = min(prev, t[i][0] * n / (i + 1))
        q[t[i][1]] = prev
    return q, n


def unit_text(unit):
    return NOCLASS_TOK.sub("nc", unit)


def agreement(m, toks, first1, last1):
    """for a block of 2 unit copies: positions at which the two copies carry the same signed token"""
    try:
        ug, nr = int(float(m["unit_genes"])), int(float(m["n_repeats"]))
    except (ValueError, KeyError):
        return ""
    if nr != 2 or first1 is None or last1 - first1 + 1 != 2 * ug:
        return ""
    a, b = toks[first1 - 1:first1 - 1 + ug], toks[first1 - 1 + ug:last1]
    same = sum(1 for x, y in zip(a, b) if x == y and not x.startswith("nc"))
    return f"the two copies of the unit agree at {same} of {ug} positions"


def wording(m, q, ntests, agree=""):
    k = KIND.get(m["kind"], m["kind"].replace("_", " "))
    p = m.get("order_p", "")
    if p in ("", "nan"):
        return f"{k}: not tested ({m.get('reason', '') or 'no order test'})"
    pq = f"nominal P {float(p):.3g} from 199 draws; BH q {q:.2g} over the {ntests} order tests of the run"
    if m["called"] == "True":
        return f"candidate {k} {unit_text(m['unit'])} x{m['n_repeats']} (order test, {pq}" + (f"; {agree}" if agree else "") + ")"
    return f"{k}: tested, not called (P {float(p):.3g})"


def label_union():
    """members of the cluster table of record, union of the three TRIM16-like labels over the locus -> {cluster: set of 'hap:gene'}"""
    out = collections.defaultdict(set)
    for r in L.read_tsv(os.path.join(L.L21, "RESULTS", "inputs_derived", "clusters_bp_gap_500kb_v1.0.2_2026-12-01.tsv")):
        if r["gfc_id"] in ("GFC007", "GFC008", "GFC009"):
            for cid, (hap, ch, lo, hi) in LOCUS.items():
                if r["chrom"] == ch and int(r["end"]) >= lo and int(r["start"]) <= hi:
                    out[cid] |= {hap + ":" + g for g in r["gids"].split(";")}
    return out


def sd_one_end(chrom, lo, hi, sd):
    """SD pairs of lane L95 with exactly ONE end overlapping the span [lo, hi] (1-based closed) by >= 1 bp, the other end outside it"""
    n = m = 0
    for r in sd:
        a = r["A_chromosome"] == chrom and int(r["A_start"]) <= hi and int(r["A_end"]) >= lo
        b = r["B_chromosome"] == chrom and int(r["B_start"]) <= hi and int(r["B_end"]) >= lo
        if a != b:
            if r["A_chromosome"] == r["B_chromosome"]:
                n += 1
            else:
                m += 1
    return n, m


def runs_with_unstranded(strands):
    """strand runs when a copy without strand is its own run"""
    s = [x if x in ("+", "-") else "." for x in strands]
    return sum(1 for i, x in enumerate(s) if i == 0 or x != s[i - 1] or x == ".")
