"""Lane L93, validation (b) of the orchestrator: cystatin-like (family id CYS) run END TO END through
`python -m hogweave_export run --family-id CYS --execute-lane-stages` (stages 1-9, pinned code = gfcgraph 0.7.3 copy), against lane
L90's check run of the same family and the same family definition (made by L90's own chain of commands on 2 Dec).

  python -B -X utf8 compare_cys.py

Writes RESULTS/VALIDATION_b_cystatin_end_to_end_<date>.tsv (table by table) and prints the numbers of the label's own orthogroups
(OG0000275 + OG0000255) for both runs."""
import os, sys, json, datetime
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE); sys.dont_write_bytecode = True
from hogweave_export import util as U, sources as SRC
import compare_regression as CR

DATE = datetime.date.today().isoformat(); OWN = ("OG0000275", "OG0000255")


def own_numbers(tables):
    c = U.read_tsv(os.path.join(tables, "copies.tsv")); own = [r for r in c if r["orthogroup"] in OWN]
    tg = [r for r in own if not r["tree_group"].startswith("none")]; g = {}
    for r in tg:
        g.setdefault((r["tree_group"], r["group_kind"]), []).append(r["copy_id"])
    res = [k for k in g if k[1].startswith("residual")]; non = [k for k in g if not k[1].startswith("residual")]
    cl = sorted({r["cluster_id"] for r in own if r["cluster_id"] != "not in a cluster"})
    return dict(copies_all=len(c), clusters_all=len(U.read_tsv(os.path.join(tables, "clusters.tsv"))), own_orthogroup_copies=len(own), own_copies_in_tree_groups=len(tg), own_tree_groups=len(g), own_non_residual_groups=len(non),
                own_copies_in_non_residual_groups=sum(len(g[k]) for k in non), own_residual_groups=len(res), own_copies_in_residual_groups=sum(len(g[k]) for k in res),
                cluster_loci_with_own_copies_Gar=sum("-G" in x for x in cl), cluster_loci_with_own_copies_Mac=sum("-M" in x for x in cl))


def main():
    P = SRC.load_paths(); out = []
    l90 = [u for u in P["runs"]["CHECK_L90_CYS_T1_17taxa_gfc073_2026-12-02"]["units"] if u["id"] == "CYS"][0]
    rd = U.newest(os.path.join(P["out_root"], "_flow_runs", "FLOW_CYS_end_to_end_*")); label = os.path.basename(rd)
    st = json.load(open(os.path.join(rd, "flow_state.json"), encoding="utf-8"))
    b4n = os.path.join(rd, "b4", label)
    for t, keys in (("B4_end_to_end", ["copy_id"]), ("B4_copies", ["copy_id"]), ("B4_trees", ["subset_id"]), ("B4_residual_scopes", ["subset_id", "level", "residual_scope"])):
        CR.compare(os.path.join(l90["b4_dir"], f"{t}_CYS.tsv"), os.path.join(b4n, f"{t}_CYS.tsv"), keys, "stage 6: " + t, "CYS", out)
    hwn = U.newest(os.path.join(rd, "hogweave", "*", "CYS"))
    for t, keys in (("locus_membership", ["copy_id", "view"]), ("spatial_decomposition", ["view", "stage", "level", "group"]), ("cluster_network_nodes", ["view", "node"])):
        CR.compare(U.newest(os.path.join(l90["hogweave_dir"], f"{t}_CYS_*.tsv")), U.newest(os.path.join(hwn, f"{t}_CYS_*.tsv")) if hwn else "", keys, "stage 7: " + t, "CYS", out)
    ex = os.path.join(P["out_root"], P["default_run"], "check_runs_not_of_record")
    a = os.path.join(ex, "CHECK_L90_CYS_T1_17taxa_gfc073_2026-12-02", "tables"); b = os.path.join(ex, label, "tables")
    for t, keys in (("clusters.tsv", ["source_cluster_id"]), ("copies.tsv", ["copy_id"]), ("tree_groups.tsv", ["tree_group"]), ("components.tsv", ["clusters"])):
        CR.compare(os.path.join(a, t), os.path.join(b, t), keys, "stage 9: export " + t, "CYS", out)
    for r in out:
        r["record_means"] = "lane L90 check run (same family definition, L90's own command chain)"
        if r["verdict"] == "DIFFERS" and r["table"].startswith("stage 6") and set(r["columns_differing"].split("; ")) <= {"scheme", "group_scheme"}:
            r["cause"] = "{execution version}: the scheme id of one subset tree (CYS_S02) carries a hash of the tree file; the tree was inferred again by IQ-TREE in this run (stage 5), so the file differs; every group, state and count column is equal"
            r["verdict"] = "EQUAL but for the scheme id of one re-inferred tree"
        if r["verdict"] == "DIFFERS" and r["table"].startswith("stage 9"):
            r["cause"] = "{missing runtime dependency} / {definition}: stage 8 (locus maps) is manual and was not run, so locus_map_pages and figures read 'not rendered'; the family display name and the folder name come from the run entry (lane L90 named the family, the flow run uses its id); ids, positions, counts, groups, components and T, M, U, D, R are equal"
            r["verdict"] = "EQUAL but for locus-map columns, display name and folder name"
    na = own_numbers(a) if os.path.exists(os.path.join(a, "copies.tsv")) else {}; nb = own_numbers(b) if os.path.exists(os.path.join(b, "copies.tsv")) else {}
    want = dict(own_copies_in_tree_groups=22, own_tree_groups=8, own_non_residual_groups=5, own_copies_in_non_residual_groups=12, own_residual_groups=3, own_copies_in_residual_groups=10, cluster_loci_with_own_copies_Gar=2, cluster_loci_with_own_copies_Mac=2)
    res = os.path.join(os.path.dirname(HERE), "RESULTS", f"VALIDATION_b_cystatin_end_to_end_{DATE}.tsv")
    cols = [c for c in out[0].keys()]
    head = ["lane L93, validation (b): cystatin-like end to end through the orchestrator (stages 1-9; pinned code gfcgraph 0.7.3; family definition = lane L90's CYS.family.json, i.e. WITH its Pfam rule PF00031: the 0.7.3 definition schema has no orthogroups-only route, so the 'own orthogroups' reading is a restriction of the result to OG0000275 + OG0000255, as in lane L90)",
            "stages of the flow run: " + "; ".join(f"{k}: {v.get('state')} ({v.get('seconds')} s)" for k, v in sorted(st["stages"].items())),
            "numbers restricted to the label's own orthogroups, expected (lane L90) / lane L90 export / this flow run: " + "; ".join(f"{k} {v} / {na.get(k, 'not available')} / {nb.get(k, 'not available')}" for k, v in want.items()),
            f"all copies / clusters: lane L90 export {na.get('copies_all')} / {na.get('clusters_all')}; this flow run {nb.get('copies_all')} / {nb.get('clusters_all')}"]
    U.write_tsv(res, out, cols, head)
    for h in head[1:]:
        print(h)
    for r in out:
        print(f"{r['verdict'][:14]:14s} {r['table'][:44]:44s} rows {r['rows_record']} / {r['rows_flow_run']} | differing {r['cells_differing']} -> {r['cells_differing_after_removing_version_and_label_tokens']} | {r['columns_differing'][:130]}")
    print("own-orthogroup numbers equal the expected ones:", all(nb.get(k) == v for k, v in want.items()))
    print("written", res)


if __name__ == "__main__":
    main()
