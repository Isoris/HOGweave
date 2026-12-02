"""Lane L104: what changed between run 1 (members by the interval of the gene record of the annotation; kept under
RESULTS\\run1_annotation_intervals) and run 2 (members by the copies.tsv interval and strand; the outputs of record of this lane).

    python -B compare_runs.py        -> RESULTS\\CHANGES_run1_vs_run2_per_cluster_2026-12-02.tsv (81 rows)"""
import collections
import os
import re
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import l104_paths as L                      # noqa: E402

R1 = os.path.join(L.RES, "run1_annotation_intervals")
A1 = os.path.join(L.BIG, "additions_run1_annotation_intervals", L.RUN_NAME)
FLAG = re.compile(r"^[PSX]\d")


def load(res, add):
    per = {r["cluster_id"]: r for r in L.read_tsv(os.path.join(res, f"organisation_per_cluster_UNITS_{L.DATE}.tsv"))}
    gp = collections.defaultdict(list)
    for r in L.read_tsv(os.path.join(res, f"organisation_gene_path_UNITS_{L.DATE}.tsv")):
        if r["unit_kind"] == "member":
            gp[r["cluster_id"]].append(r)
    for v in gp.values():
        v.sort(key=lambda r: int(r["order"]))
    oth = collections.Counter(r["cluster_id"] for r in L.read_tsv(os.path.join(res, f"organisation_gene_path_UNITS_{L.DATE}.tsv")) if r["unit_kind"] != "member")
    fl = {r["cluster_id"]: r for r in L.read_tsv(os.path.join(add, "cluster_pattern_flags.tsv"))}
    bd = {r["cluster_id"]: r for r in L.read_tsv(os.path.join(add, "cluster_spacing_boundaries.tsv"))}
    return per, gp, fl, bd, oth


def main():
    p1, g1, f1, b1, o1 = load(R1, A1)
    p2, g2, f2, b2, o2 = load(L.RES, L.ADD)
    FL = [k for k in next(iter(f2.values())) if FLAG.match(k)]
    rows = []
    tot = collections.Counter()
    for c in p2:
        a, b = g1[c], g2[c]
        ia = {r["copy_id"]: r for r in a}
        moved = [r["copy_id"] for r in b if (ia[r["copy_id"]]["start"], ia[r["copy_id"]]["end"]) != (r["start"], r["end"])]
        strand = [r["copy_id"] for r in b if ia[r["copy_id"]]["strand_chrom"] != r["strand_chrom"]]
        order = [r["copy_id"] for r in a] != [r["copy_id"] for r in b]
        cls = sum(1 for r in b if ia[r["copy_id"]]["label_path"] != r["label_path"])
        own = bool(moved or strand)
        cause_own = f"{{definition}}: {len(moved)} member(s) of this cluster enter by the copies.tsv interval instead of the interval of the gene record" + (f"; {len(strand)} by another strand" if strand else "")
        cause_run = "{definition}: no member of this cluster changed; a run-level quantity changed because other clusters changed (Benjamini-Hochberg q over the tested clusters, power table of the gradient test)"
        cause = cause_own if own else cause_run
        ch = []

        def cmp(name, x, y, num=False):
            if num:
                try:
                    if abs(float(x) - float(y)) <= 1e-9 * max(1.0, abs(float(x))):
                        return
                except ValueError:
                    pass
            if x != y:
                ch.append(f"{name}: {x} -> {y}")
                tot[name.split(" ")[0]] += 1
        if order:
            ch.append("member order: " + " ".join(r["copy_id"] for r in a) + " -> " + " ".join(r["copy_id"] for r in b))
            tot["member_order"] += 1
        cmp("signed_class_path", p1[c]["signed_class_path"], p2[c]["signed_class_path"])
        cmp("n_sequence_classes", p1[c]["n_sequence_classes"], p2[c]["n_sequence_classes"])
        cmp("strand_runs", p1[c]["strand_runs"], p2[c]["strand_runs"])
        cmp("modules", p1[c]["modules"], p2[c]["modules"])
        cmp("periodic_module_statement", p1[c]["periodic_module_statement"], p2[c]["periodic_module_statement"])
        cmp("spacing_structure", p1[c]["spacing_structure"], p2[c]["spacing_structure"])
        cmp("boundary_step_bp", p1[c]["l104__boundary_step_bp"], p2[c]["l104__boundary_step_bp"], True)
        cmp("n_subarrays", p1[c]["n_subarrays"], p2[c]["n_subarrays"])
        cmp("median_distance_between_members_bp", p1[c]["median_distance_between_members_bp"], p2[c]["median_distance_between_members_bp"], True)
        cmp("n_other_units_in_span", o1.get(c, 0), o2.get(c, 0))
        cmp("sd_pairs_both_ends_inside", p1[c]["l104__sd_pairs_both_ends_inside"], p2[c]["l104__sd_pairs_both_ends_inside"])
        cmp("projection_state", p1[c]["l104__projection_state"], p2[c]["l104__projection_state"])
        fd = [f"{k}: {f1[c].get(k) or 'not evaluable'} -> {f2[c].get(k) or 'not evaluable'}" for k in FL if f1[c].get(k) != f2[c].get(k)]
        if fd:
            tot["flags(clusters)"] += 1
            tot["flags(cells)"] += len(fd)
        q = ""
        if c in b1 and c in b2 and (b1[c]["q_position_null"] != b2[c]["q_position_null"]):
            q = f"q position null {b1[c]['q_position_null']} -> {b2[c]['q_position_null']}"
        pc = ""
        try:
            d1, d2 = float(p1[c]["l104__PC1"]), float(p2[c]["l104__PC1"])
            e1, e2 = float(p1[c]["l104__PC2"]), float(p2[c]["l104__PC2"])
            if abs(d1 - d2) > 1e-4 or abs(e1 - e2) > 1e-4:
                pc = f"axis 1 {d1:.3f} -> {d2:.3f}; axis 2 {e1:.3f} -> {e2:.3f}"
        except ValueError:
            pass
        anything = bool(ch or fd or q or pc or moved or strand or cls)
        tot["clusters_with_any_change"] += anything
        tot["clusters_with_member_interval_changed"] += bool(moved)
        rows.append(dict(cluster_id=c, family_id=p2[c]["family_id"], n_members=p2[c]["n_members"], members_with_other_interval=len(moved), members_with_other_strand=len(strand),
                         member_order_changed="yes" if order else "no", members_with_other_sequence_class=cls,
                         classes_changed="no (same proteins, same pool, same cut-off)" if not cls else f"yes: {cls}", flags_changed=" || ".join(fd) or "none",
                         modules_changed=next((x for x in ch if x.startswith("modules")), "no"), boundaries_changed="; ".join(x for x in ch if x.startswith(("spacing_structure", "boundary_step_bp", "n_subarrays"))) or "no",
                         q_position_null_changed=q or "no", position_on_model_of_record_changed=pc or "no", other_changes=" || ".join(x for x in ch if not x.startswith(("modules", "spacing_structure", "boundary_step_bp", "n_subarrays"))) or "none",
                         any_change="yes" if anything else "no", cause=cause if anything else "no change", members_moved="; ".join(moved)))
    cols = ["cluster_id", "family_id", "n_members", "any_change", "members_with_other_interval", "members_with_other_strand", "member_order_changed", "members_with_other_sequence_class", "classes_changed",
            "flags_changed", "modules_changed", "boundaries_changed", "q_position_null_changed", "position_on_model_of_record_changed", "other_changes", "cause", "members_moved"]
    L.write_tsv(os.path.join(L.RES, f"CHANGES_run1_vs_run2_per_cluster_{L.DATE}.tsv"), rows, cols,
                L.HEAD + ["one row per unit cluster: run 1 (members placed by the interval of the gene record of the annotation; RESULTS\\run1_annotation_intervals) -> run 2 (members placed by the copies.tsv interval and strand; outputs of this lane)",
                          "seeds are per cluster id and did not change; sequence classes use the same proteins and the same pool; every change has its cause in braces in the column cause"])
    print("clusters:", len(rows), dict(tot))
    for r in rows:
        if r["any_change"] == "yes":
            print("  ", r["cluster_id"], "| moved", r["members_with_other_interval"], "| order", r["member_order_changed"], "| flags", r["flags_changed"][:160], "| modules", r["modules_changed"][:80], "| bounds", r["boundaries_changed"][:100])


if __name__ == "__main__":
    main()
