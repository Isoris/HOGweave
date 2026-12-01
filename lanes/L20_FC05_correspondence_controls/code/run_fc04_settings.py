"""F-C05 controls on the cluster calls the author is choosing between (order F-C04, lane L19) beside the legacy calls.

Settings: legacy M047 gap rule (W32 table; >= 3 and >= 5 copies) and the rank-first calls of F-C04, label universe, original
rank lane, rank gap (delta_r_max) 1, 2, 3 x minimum size 3 and 5. For each setting and each tolerance of the S009 grid
(10 anchors, margin 100 kb, orthogroup cut 0.5): classes per pair, C016 in-silico plants and C017 shuffles on the real
evidence, each cell called / tested. Fixtures are not rerun here: they call their clusters with the M047 rule and do not
depend on the real cluster table. No rule is chosen by this script.
Usage: python run_fc04_settings.py [--shuffles 200] [--tag 2026-11-30]
"""
import sys, os, time, json, argparse
sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import run_fc05_controls as R
from fc05_controls import inputs, controls as C
from fc05_controls.matcher import Params

FC04 = r"F:\data\_WL_GFC_SD_closure_2026-11-29\L19_FC04_rank_first_clusters\RESULTS\FC04_candidate_membership_and_boundary_table_2026-11-30.tsv"
ap = argparse.ArgumentParser(); ap.add_argument("--shuffles", type=int, default=200); ap.add_argument("--tag", default="2026-11-30"); a = ap.parse_args()
cfgp = os.path.join(HERE, "config", "inputs_w32_2026-11-30.json"); cfg = json.load(open(cfgp, encoding="utf-8"))
legacy, ev, info = inputs.load_real(cfgp)
head = {c.group for c in legacy if c.member_set == "catalogue 132"}          # the 132 labels of the headline, same set for every setting
SET = [("legacy gap rule 500 kb, >= 3 copies", legacy, "W32 table of record (v1.0, no mask)"),
       ("legacy gap rule 500 kb, >= 5 copies", [c for c in legacy if c.n_members >= 5], "W32 table of record, filtered")]
for dr in (1, 2, 3):
    for k in (3, 5):
        cl, _ = inputs.load_clusters(FC04, where={"universe": "label", "rank_lane": "original", "delta_r_max": dr}, min_members=k)
        SET.append((f"rank gap {dr}, >= {k} copies", cl, "F-C04 label universe, original rank lane (v1.0.2 masks applied)"))
rows, summ = [], []; t0 = time.time(); n_done = 0; total = len(SET) * len(R.TOLS)
for name, cl, src in SET:
    ev.__dict__.pop("_slot_models", None)
    for c in cl:
        c.member_set = "catalogue 132" if c.group in head else "other"
    for c in cl:
        c.is_largest = False
    best = {}
    for c in cl:
        k = (c.group, c.hap)
        if k not in best or (-c.n_members, c.chrom, c.start) < (-best[k].n_members, best[k].chrom, best[k].start):
            best[k] = c
    for c in best.values():
        c.is_largest = True
    ng = sum(c.hap == "Gar" for c in cl); nm = len(cl) - ng
    base = None
    for tol in R.TOLS:
        p = Params(tol=tol); tc = time.time()
        rs, cls = R.real_summary(cl, ev, p)
        if tol == 1_000_000:
            pass
        r = C.real_plants(cl, ev, p, p_ref=Params())[0] + C.c017_shuffles([C.slot_model(ev, cl, ev, p)], p, a.shuffles, 11, "real")
        for x in r:
            x.update(setting=name, clusters_source=src, n_Gar_clusters=ng, n_Mac_clusters=nm)
        rs.update(setting=name, clusters_source=src); rows += r; summ.append(rs); n_done += 1
        el = time.time() - t0
        print(f"[{el:6.0f}s] {name} tol {tol}: {time.time() - tc:.1f} s; done {n_done}/{total}; projected total {el / n_done * total / 60:.1f} min", flush=True)
hdr = ["F-C05 controls per cluster-call setting (legacy gap rule and F-C04 rank-first calls), real evidence, pre-freeze; no rule is chosen here",
       "per cell: called / tested (n, observed), Wilson 95% interval; POS- passes at >= 0.80, NEG- at <= 0.05; plants = in-silico moves (reference-side check, not real-data validation)",
       "plants are drawn from the pairs that the default rule calls concordant IN THAT SETTING (at most 3 per family), so n differs between settings",
       "anchors per edge 10, margin 100 kb, orthogroup cut 0.5; tolerance in column tol; k-mer line (C2) = W32 records matched by coordinates and family label"]
cols = ["setting", "clusters_source", "n_Gar_clusters", "n_Mac_clusters"] + R.COLS
R.write(os.path.join(R.RES, f"FC05_controls_by_cluster_setting_{a.tag}.tsv"), rows, cols, hdr)
sc = ["setting", "clusters_source", "tol", "Gar_clusters", "Mac_clusters", "n_pairs_classed", "n_consensus_pairs", "Gar_clusters_with_consensus", "Mac_clusters_with_consensus",
      "largest_to_largest", "largest_to_largest_of", "largest_to_largest_scope", "concordant counterpart", "syntenic counterpart with internal rearrangement", "one-to-many", "relocated candidate", "unresolved"]
R.write(os.path.join(R.RES, f"FC05_classes_by_cluster_setting_{a.tag}.tsv"), summ, sc, hdr + ["largest_to_largest_of = labels of the 132-label catalogue that have a cluster in both haplotypes under the setting"])
