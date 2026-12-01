"""Component shapes (L08 API: add_locus_matches + build_components, edges = pairs where B and C agree) per cluster-call
setting, default parameters. Companion of run_fc04_settings.py. Usage: python components_by_setting.py"""
import sys, os, json, collections
sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import run_fc05_controls as R
from fc05_controls import inputs, matcher, graphio
FC04 = r"F:\data\_WL_GFC_SD_closure_2026-11-29\L19_FC04_rank_first_clusters\RESULTS\FC04_candidate_membership_and_boundary_table_2026-11-30.tsv"
cfgp = os.path.join(HERE, "config", "inputs_w32_2026-11-30.json")
legacy, ev, info = inputs.load_real(cfgp)
SET = [("legacy gap rule 500 kb, >= 3 copies", legacy), ("legacy gap rule 500 kb, >= 5 copies", [c for c in legacy if c.n_members >= 5])]
for dr in (1, 2, 3):
    for k in (3, 5):
        SET.append((f"rank gap {dr}, >= {k} copies", inputs.load_clusters(FC04, where={"universe": "label", "rank_lane": "original", "delta_r_max": dr}, min_members=k)[0]))
rows = []
for name, cl in SET:
    pairs, _ = matcher.match(cl, ev)
    g, vid, lid, comps, n = graphio.to_graph(cl, pairs, edges="consensus"); G = graphio.gfcgraph()
    sh = collections.Counter(g.nodes[c]["shape"] for c in comps)
    st = collections.Counter((g.nodes[l]["hap"], G.r5_state(g, l)[0]) for l in lid.values())
    big = max((g.nodes[c]["n_loci"] for c in comps), default=0)
    rows.append(dict(setting=name, Gar_clusters=sum(c.hap == "Gar" for c in cl), Mac_clusters=sum(c.hap == "Mac" for c in cl), pairs_B_and_C=sum(1 for e in pairs if e["B_and_C"]),
                     components=len(comps), one_to_one=sh.get("1:1", 0), Gar1_MacN=sh.get("1:n", 0), GarN_Mac1=sh.get("n:1", 0), many_to_many=sh.get("n:n", 0), largest_component_loci=big,
                     Gar_matched=st[("Gar", "matched")], Gar_unresolved=st[("Gar", "unresolved")], Mac_matched=st[("Mac", "matched")], Mac_unresolved=st[("Mac", "unresolved")]))
    print(rows[-1], flush=True)
R.write(os.path.join(R.RES, "FC05_components_by_cluster_setting_2026-11-30.tsv"), rows, list(rows[0]),
        ["matched components per cluster-call setting, default parameters (tolerance 1 Mb, 10 anchors, margin 100 kb); edges = cluster pairs where collinearity and DNA agree; orthogroup share is not an edge",
         "read through gfcgraph add_locus_matches + build_components; pre-freeze; no absence record supplied, so an unmatched locus is unresolved, never absent"])
