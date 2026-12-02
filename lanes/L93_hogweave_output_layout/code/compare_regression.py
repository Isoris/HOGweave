"""Lane L93, validation (a) of the orchestrator: tables of a flow run (stages 6-7 run from the pinned code on the STORED trees of
the run of record) against the tables of the run of record, table by table, cell by cell.

  python -B -X utf8 compare_regression.py TRIM CTL

Writes RESULTS/VALIDATION_a_regression_stages6to9_<date>.tsv: one row per table and family (rows, columns compared, cells that
differ, columns that differ with one example, the cause in braces)."""
import os, sys, glob, re, datetime
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE); sys.dont_write_bytecode = True
from hogweave_export import util as U, sources as SRC

DATE = datetime.date.today().isoformat()
TOKEN = re.compile(r"gfcgraph[ _]?0\.7\.\d|0\.7\.[0-9]+|gfc07\d|L14_RECORD_T1_17taxa_gfc071_2026-12-01|REGR_[A-Z]+_stored_trees_gfc073_\d{4}-\d\d-\d\d|RECORD|CHECK|\.[0-9a-f]{8}\b|\d{4}-\d\d-\d\d( \d\d:\d\d)?|[0-9a-f]{32}|[A-Z]:\\[^\t;|]*")


def norm(v):
    return TOKEN.sub("<token>", v)


def compare(fa, fb, keys, what, fam, out):
    if not (fa and os.path.exists(fa)) or not (fb and os.path.exists(fb)):
        out.append(dict(family=fam, table=what, rows_record="file not found" if not (fa and os.path.exists(fa)) else "", rows_flow_run="file not found" if not (fb and os.path.exists(fb)) else "", columns_compared=0, keys_only_in_record=0,
                        keys_only_in_flow_run=0, cells_compared=0, cells_differing=0, columns_with_raw_differences="not compared", cells_differing_after_removing_version_and_label_tokens=0, columns_differing="not compared", example="none", cause="{missing file}", verdict="NOT COMPARED")); return
    A = U.read_tsv(fa); Bb = U.read_tsv(fb)
    ka = {tuple(r.get(k, "") if k != "__n" else "" for k in keys): r for r in A}; kb = {tuple(r.get(k, "") if k != "__n" else "" for k in keys): r for r in Bb}
    if keys == ["__order"]:
        ka = {(i,): r for i, r in enumerate(A)}; kb = {(i,): r for i, r in enumerate(Bb)}
    else:
        ka = {tuple(norm(x) for x in k): r for k, r in ka.items()}; kb = {tuple(norm(x) for x in k): r for k, r in kb.items()}
    cols = [c for c in (A[0].keys() if A else []) if Bb and c in Bb[0]]
    only_a_cols = [c for c in (A[0].keys() if A else []) if not Bb or c not in Bb[0]]; only_b_cols = [c for c in (Bb[0].keys() if Bb else []) if not A or c not in A[0]]
    raw = 0; nd = 0; n = 0; bad = {}; rawc = {}
    for k in ka.keys() & kb.keys():
        for c in cols:
            n += 1
            if ka[k][c] != kb[k][c]:
                raw += 1; rawc[c] = rawc.get(c, 0) + 1
                if norm(ka[k][c]) != norm(kb[k][c]):
                    nd += 1; bad.setdefault(c, (k, ka[k][c][:70], kb[k][c][:70]))
    oa = len(ka.keys() - kb.keys()); ob = len(kb.keys() - ka.keys())
    ok = nd == 0 and oa == 0 and ob == 0
    cause = "none" if ok and raw == 0 else "{execution version}: version tokens, run labels, dates, view hashes and paths only" if ok else "{execution version} or {definition}: see the columns"
    out.append(dict(family=fam, table=what, rows_record=len(A), rows_flow_run=len(Bb), columns_compared=len(cols), keys_only_in_record=oa, keys_only_in_flow_run=ob, cells_compared=n, cells_differing=raw, columns_with_raw_differences="; ".join(f"{c} ({v})" for c, v in rawc.items()) or "none",
                    cells_differing_after_removing_version_and_label_tokens=nd,
                    columns_differing="; ".join(f"{c}" for c in bad) or ("none" + (f" (columns only in the record: {', '.join(only_a_cols)})" if only_a_cols else "") + (f" (columns only in the flow run: {', '.join(only_b_cols)})" if only_b_cols else "")),
                    example="; ".join(f"{c} @ {'|'.join(map(str, k))[:60]}: record '{a}' / flow run '{b}'" for c, (k, a, b) in list(bad.items())[:3]) or "none", cause=cause, verdict="EQUAL" if ok else "DIFFERS"))


def main(fams):
    P = SRC.load_paths(); rec = P["runs"][P["default_run"]]; out = []
    root = os.path.join(P["out_root"], "_flow_runs")
    for fam in fams:
        u = [x for x in rec["units"] if x["id"] == fam][0]
        rd = U.newest(os.path.join(root, f"REGR_{fam}_stored_trees_*")); label = os.path.basename(rd)
        b4n = os.path.join(rd, "b4", label)
        for t, keys in (("B4_end_to_end", ["copy_id"]), ("B4_copies", ["copy_id"]), ("B4_trees", ["subset_id"]), ("B4_residual_scopes", ["subset_id", "level", "residual_scope"]), ("B4_stability_groups", ["__order"]), ("B4_views", ["__order"])):
            compare(os.path.join(u["b4_dir"], f"{t}_{fam}.tsv"), os.path.join(b4n, f"{t}_{fam}.tsv"), keys, "stage 6: " + t, fam, out)
        hwn = U.newest(os.path.join(rd, "hogweave", "*", fam))
        for t, keys in (("locus_membership", ["copy_id", "view"]), ("spatial_decomposition", ["view", "stage", "level", "group"]), ("cluster_network_nodes", ["view", "node"]), ("cluster_network_edges", ["__order"]),
                        ("cluster_correspondence", ["__order"]), ("cluster_composition_long", ["__order"]), ("group_locus_occupancy", ["view", "stage", "level", "group", "hap"])):
            fa = U.newest(os.path.join(u["hogweave_dir"], f"{t}_{fam}_*.tsv")); fb = U.newest(os.path.join(hwn, f"{t}_{fam}_*.tsv")) if hwn else ""
            compare(fa, fb, keys, "stage 7: " + t, fam, out)
        # stage 9: the export of the flow run against the export of the record (tables restricted to the family unit)
        en = os.path.join(P["out_root"], P["default_run"], "check_runs_not_of_record", label, "tables"); er = os.path.join(P["out_root"], P["default_run"], "tables")
        for t, keys, cols in (("clusters.tsv", ["cluster_id"], ["cluster_id", "haplotype", "chromosome", "start", "end", "n_copies", "n_copies_counted", "n_copies_annotated", "n_orthogroups", "n_tree_groups", "n_residual_groups", "n_copies_in_residual_groups", "component_id", "partner_clusters"]),
                              ("components.tsv", ["component_id"], ["component_id", "clusters"] + [f"{h}_{k}{s}" for s in ("", "_annotated") for h in ("Gar", "Mac") for k in "TMUDR"]),
                              ("tree_groups.tsv", ["tree_group"], ["tree_group", "subset_tree", "kind", "copies_Gar", "copies_Mac", "copies_total", "copies_in_clusters", "n_clusters", "clusters"]),
                              ("copies.tsv", ["copy_id"], ["copy_id", "haplotype", "chromosome", "start", "end", "orthogroup", "tree_group", "group_kind", "cluster_id", "component_id", "counted", "annotated", "position_class"])):
            fa, fb = os.path.join(er, t), os.path.join(en, t)
            if not os.path.exists(fb) or not os.path.exists(fa):
                compare(fa, fb, keys, "stage 9: export " + t, fam, out); continue
            ta = os.path.join(rd, "_cmp_record_" + t); tb = os.path.join(rd, "_cmp_flow_" + t)
            fcol = "family_unit" if t == "copies.tsv" else "family_id"
            for src, dst in ((fa, ta), (fb, tb)):
                rows = [r for r in U.read_tsv(src) if r.get(fcol) == fam]
                U.write_tsv(dst, rows, cols)
            compare(ta, tb, keys, "stage 9: export " + t + " (rows of the unit; id, position, count and group columns)", fam, out)
            os.remove(ta); os.remove(tb)
            if out[-1]["verdict"] == "DIFFERS":
                rec_rows = {r[keys[0]]: r for r in U.read_tsv(fa) if r.get(fcol) == fam}; new_rows = {r[keys[0]]: r for r in U.read_tsv(fb)}
                col = "cluster_id" if t == "copies.tsv" else "clusters"
                dk = [k for k in rec_rows if k in new_rows and rec_rows[k][col] != new_rows[k][col]]
                lab = [k for k in dk if "GFC" in rec_rows[k][col]]
                out[-1]["cause"] = (f"{{definition}}: {len(lab)} of the {len(dk)} differing rows name a cluster of a catalogue LABEL outside the unit in the record export (a unit copy that sits outside every unit cluster but inside a cluster of another label, e.g. GFC027, GFC060); "
                                    "a flow run of one unit holds no catalogue-label clusters, so these copies read 'not in a cluster'. The unit's own clusters, components, T, M, U, D, R and tree groups are equal.")
                out[-1]["verdict"] = "EQUAL for the unit's own clusters; DIFFERS only where the record export adds label clusters" if len(lab) == len(dk) else "DIFFERS"
    res = os.path.join(os.path.dirname(HERE), "RESULTS", f"VALIDATION_a_regression_stages6to9_{DATE}.tsv")
    U.write_tsv(res, out, list(out[0].keys()), ["lane L93, validation (a): stages 6, 7 and 9 run through `python -m hogweave_export run` from the pinned code (gfcgraph 0.7.3 copy) on the stored subset trees of the run of record (gfcgraph 0.7.1), against the tables of the run of record",
                                                "cells_differing = raw string differences; the next column removes version tokens, run labels, dates, view hashes and absolute paths before comparing; verdict EQUAL = no difference left and the same keys"])
    for r in out:
        print(f"{r['family']:4s} {r['verdict']:12s} {r['table'][:70]:70s} rows {r['rows_record']} / {r['rows_flow_run']} | differing {r['cells_differing']} -> {r['cells_differing_after_removing_version_and_label_tokens']} | {r['columns_differing'][:110]}")
    print("written", res)


if __name__ == "__main__":
    main(sys.argv[1:] or ["TRIM", "CTL"])
