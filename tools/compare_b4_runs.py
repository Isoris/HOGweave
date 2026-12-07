"""Compare two B4 run folders of one family copy by copy (for example the stored loss-aware scheme against the rerun under
the author's root rule). Groups are compared as MEMBER SETS at the primary level (column `group` of B4_end_to_end), per subset
tree; group ids are not compared. No gain or loss is inferred: a copy without a group in one run is a state of that run.

    python -B tools/compare_b4_runs.py --a <run folder A> --b <run folder B> --family TRIM --label-a "..." --label-b "..." --out <folder>

Writes (prefix B4_compare_<FAM>_): counts.tsv (one row per quantity, A, B, B - A), transitions.tsv (assignment state in A x
in B), copies_changed.tsv (every copy whose state, group membership or group kind differs), groups.tsv (every member set with
the run(s) that hold it), and prints the counts."""
import argparse
import collections
import json
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from hogweave_modules import contract as K  # noqa: E402


def read_run(folder, fam):
    rows = K.read_tsv(os.path.join(folder, "B4_end_to_end_%s.tsv" % fam))
    info = {}
    p = os.path.join(folder, "B4_run_info_%s.json" % fam)
    if os.path.exists(p):
        with open(p, encoding="utf-8") as fh:
            info = json.load(fh)
    return rows, info


def groups_of(rows):
    """-> {(subset, frozenset of member copy ids): dict(kind, haps)} for the copies with a group"""
    mem = collections.defaultdict(list)
    for r in rows:
        if r.get("group"):
            mem[(r.get("subset_id", ""), r["group"])].append(r)
    out = {}
    for (sub, _gid), rs in mem.items():
        haps = collections.Counter(r["hap"] for r in rs)
        comp = "Gar and Mac" if haps["Gar"] and haps["Mac"] else "Gar only" if haps["Gar"] else "Mac only" if haps["Mac"] else "other"
        out[(sub, frozenset(r["copy_id"] for r in rs))] = dict(kind=rs[0].get("group_kind", ""), n=len(rs), n_gar=haps["Gar"], n_mac=haps["Mac"], composition=comp,
                                                               group_id=rs[0]["group"])
    return out


def counts_of(rows, groups):
    c = collections.OrderedDict()
    c["copies in the table"] = len(rows)
    for st in ("assigned_root_stable_group", "in_residual_group", "unresolved_after_analysis", "leaf_excluded_from_assignment", "not_in_tree", "analysis_not_completed"):
        c["copies: " + st] = sum(r.get("assignment_state") == st for r in rows)
    c["copies: unresolved by root (assignment_cause)"] = sum(r.get("assignment_cause") == "unresolved_by_root" for r in rows)
    c["copies with a group"] = sum(bool(r.get("group")) for r in rows)
    c["groups (member sets)"] = len(groups)
    for k in ("hog", "singleton", "residual"):
        c["groups of kind " + k] = sum(g["kind"] == k for g in groups.values())
        c["copies in groups of kind " + k] = sum(g["n"] for g in groups.values() if g["kind"] == k)
    for comp in ("Gar and Mac", "Gar only", "Mac only"):
        c["groups not residual: " + comp] = sum(g["composition"] == comp and g["kind"] != "residual" for g in groups.values())
    c["groups not residual: one Gar + one Mac copy"] = sum(g["kind"] != "residual" and g["n_gar"] == 1 and g["n_mac"] == 1 and g["n"] == 2 for g in groups.values())
    c["groups not residual, more than one copy on a haplotype"] = sum(g["kind"] != "residual" and (g["n_gar"] > 1 or g["n_mac"] > 1) for g in groups.values())
    return c


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--a", required=True)
    ap.add_argument("--b", required=True)
    ap.add_argument("--family", required=True)
    ap.add_argument("--label-a", default="A")
    ap.add_argument("--label-b", default="B")
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    ra, ia = read_run(a.a, a.family)
    rb, ib = read_run(a.b, a.family)
    ga, gb = groups_of(ra), groups_of(rb)
    ca, cb = counts_of(ra, ga), counts_of(rb, gb)
    prov = K.provenance("comparison of two B4 run folders", module="compare_b4_runs", inputs=[a.a, a.b],
                        parameters=dict(family=a.family, a=a.label_a, b=a.label_b, a_root_set=ia.get("root_set", ""), b_root_set=ib.get("root_set", ""),
                                        a_gfcgraph=ia.get("gfcgraph_version", ""), b_gfcgraph=ib.get("gfcgraph_version", "")))
    head = ["A = %s (%s; gfcgraph %s)" % (a.label_a, ia.get("root_set", "root set not recorded"), ia.get("gfcgraph_version", "?")),
            "B = %s (%s; gfcgraph %s)" % (a.label_b, ib.get("root_set", "root set not recorded"), ib.get("gfcgraph_version", "?")),
            "groups are compared as member sets at the primary level; counts are counts of this family table, not family sizes; no gain or loss is inferred"]
    pre = os.path.join(a.out, "B4_compare_%s_" % a.family)
    rows = [dict(quantity=k, A=ca[k], B=cb[k], B_minus_A=cb[k] - ca[k]) for k in ca]
    same = set(ga) & set(gb)
    rows += [dict(quantity="member sets in both runs", A=len(same), B=len(same), B_minus_A=0),
             dict(quantity="member sets in both runs with the same kind", A=sum(ga[k]["kind"] == gb[k]["kind"] for k in same), B=sum(ga[k]["kind"] == gb[k]["kind"] for k in same), B_minus_A=0),
             dict(quantity="member sets only in this run", A=len(set(ga) - set(gb)), B=len(set(gb) - set(ga)), B_minus_A=len(set(gb) - set(ga)) - len(set(ga) - set(gb)))]
    K.write_tsv(pre + "counts.tsv", rows, ["quantity", "A", "B", "B_minus_A"], prov, head)
    A = {r["copy_id"]: r for r in ra}
    B = {r["copy_id"]: r for r in rb}
    ids = sorted(set(A) | set(B))
    tr = collections.Counter(((A.get(c) or {}).get("assignment_state", "copy not in the table"), (B.get(c) or {}).get("assignment_state", "copy not in the table")) for c in ids)
    K.write_tsv(pre + "transitions.tsv", [dict(state_in_A=x, state_in_B=y, n_copies=n) for (x, y), n in sorted(tr.items(), key=lambda t: -t[1])], ["state_in_A", "state_in_B", "n_copies"], prov, head)
    mem_a = {c: k for k in ga for c in k[1]}
    mem_b = {c: k for k in gb for c in k[1]}
    ch = []
    for c in ids:
        x, y = A.get(c) or {}, B.get(c) or {}
        ka, kb = mem_a.get(c), mem_b.get(c)
        if x.get("assignment_state") == y.get("assignment_state") and ka == kb and x.get("group_kind") == y.get("group_kind"):
            continue
        ch.append(dict(copy_id=c, hap=(x or y).get("hap", ""), chrom=(x or y).get("chrom", ""), start=(x or y).get("start", ""), end=(x or y).get("end", ""), subset_id=(x or y).get("subset_id", ""),
                       state_in_A=x.get("assignment_state", ""), cause_in_A=x.get("assignment_cause", ""), group_in_A=x.get("group", ""), kind_in_A=x.get("group_kind", ""), group_size_in_A=len(ka[1]) if ka else "",
                       state_in_B=y.get("assignment_state", ""), cause_in_B=y.get("assignment_cause", ""), group_in_B=y.get("group", ""), kind_in_B=y.get("group_kind", ""), group_size_in_B=len(kb[1]) if kb else "",
                       same_member_set="yes" if ka and ka == kb else "no", locus_class=(y or x).get("locus_class", ""), microsynteny_vs_group_in_A=x.get("microsynteny_vs_group", "")))
    cols = ["copy_id", "hap", "chrom", "start", "end", "subset_id", "state_in_A", "cause_in_A", "group_in_A", "kind_in_A", "group_size_in_A", "state_in_B", "cause_in_B", "group_in_B", "kind_in_B",
            "group_size_in_B", "same_member_set", "locus_class", "microsynteny_vs_group_in_A"]
    K.write_tsv(pre + "copies_changed.tsv", ch, cols, prov, head + ["start / end as in the B4 tables: 1-based closed"])
    gr = []
    for k in sorted(set(ga) | set(gb), key=lambda k: (k[0], -len(k[1]), sorted(k[1])[0])):
        g = ga.get(k) or gb.get(k)
        gr.append(dict(subset_id=k[0], n_copies=g["n"], n_gar=g["n_gar"], n_mac=g["n_mac"], composition=g["composition"], in_A="yes" if k in ga else "no", in_B="yes" if k in gb else "no",
                       kind_in_A=ga[k]["kind"] if k in ga else "", kind_in_B=gb[k]["kind"] if k in gb else "", group_id_in_A=ga[k]["group_id"] if k in ga else "",
                       group_id_in_B=gb[k]["group_id"] if k in gb else "", members=";".join(sorted(k[1]))))
    K.write_tsv(pre + "groups.tsv", gr, ["subset_id", "n_copies", "n_gar", "n_mac", "composition", "in_A", "in_B", "kind_in_A", "kind_in_B", "group_id_in_A", "group_id_in_B", "members"], prov, head)
    print("%s: A = %s | B = %s" % (a.family, a.label_a, a.label_b))
    for r in rows:
        print("  %-62s A %6s   B %6s   B - A %+d" % (r["quantity"], r["A"], r["B"], r["B_minus_A"]))
    print("  copies with a changed state, member set or kind: %d" % len(ch))
    for (x, y), n in sorted(tr.items(), key=lambda t: -t[1]):
        if x != y:
            print("  transition %s -> %s: %d" % (x, y, n))
    return 0


if __name__ == "__main__":
    sys.exit(main())
