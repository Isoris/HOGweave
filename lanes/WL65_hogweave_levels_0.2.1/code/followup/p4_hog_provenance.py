"""Phase 4 of the NLR follow-up (2026-12-07): the two HOG layers side by side, never merged.
    python -B -X utf8 p4_hog_provenance.py <levels_per_copy_NLR table (0.2.1)> <out folder>
  reconstructed 17-species HOG (HOG17r; rule-based approximation of OrthoFinder HOGs; levels N0, N1, N2, N4, N8 of that species tree)
  original 7-species OrthoFinder HOG (HOG7; files hogs/N0..N2.tsv of that run)
Node equivalence is read from the two species trees: a node of the 17-species tree and a node of the 7-species tree are 'nearest
equivalent' when the 17-species node, restricted to the 7 species, has exactly the member species of the 7-species node
{definition: the two runs sample different species, so no two nodes are identical}. Comparison on matched count-eligible copies
(a group in both layers). Reads tables only."""
import collections, csv, os, sys
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE); sys.path.insert(0, os.path.dirname(HERE)); sys.dont_write_bytecode = True
import p1_tree_evidence as P1
from hogweave import hoglayer as HL, seqnet as SN
levp, out = sys.argv[1], sys.argv[2]; os.makedirs(out, exist_ok=True)
lev = [r for r in P1.rd(levp) if r["count_eligible"] == "yes"]; row = {r["copy_id"] for r in P1.rd(P1.ROW)}
t17 = HL.read_tree(os.path.join(HL.OF17, "species_tree_label.newick")); t7 = HL.read_tree(os.path.join(HL.OF7, "species_tree_label.newick"))
f17, p17 = HL.mrca_path(t17, HL.FOCAL); f7, p7 = HL.mrca_path(t7, HL.FOCAL); sp7 = set(t7[2][t7[0]])
col17 = {n: ("HOG17r" if n == f17 else f"HOG17r_{n}") for n in p17}; col7 = {n: ("HOG7" if n == f7 else f"HOG7_{n}") for n in p7}
HEAD = ["levels table: " + levp, "HOG17r = " + HL.LABEL17 + " (not an OrthoFinder output). HOG7 = original HOG files of the 7-species OrthoFinder run. The two layers are kept apart and compared, never substituted.",
        HL.NEST + ".", "agreement of the reconstruction rule with OrthoFinder's own files, measured on the 7-species run: 2.2 % of all Gar / Mac genes and 7.9 % of the genes of the family orthogroups fall in another member set (table levels_HOG17r_rule_external_check)."]
nodes = []
for n in p17:
    m = sorted(t17[2][n]); r7 = set(m) & sp7; eq = [x for x in p7 if set(t7[2][x]) == r7]
    nodes.append(dict(tree="17-species OrthoFinder run", node=n, column=col17[n], n_member_species=len(m), member_species=";".join(m), member_species_also_in_the_7_species_panel=";".join(sorted(r7)), nearest_equivalent_node_of_the_other_tree=";".join(eq) or "none",
                      is_the_Gar_Mac_ancestor="yes" if n == f17 else "no"))
for n in p7:
    m = sorted(t7[2][n]); eq = [x for x in p17 if set(t17[2][x]) & sp7 == set(m)]
    nodes.append(dict(tree="7-species OrthoFinder run", node=n, column=col7[n], n_member_species=len(m), member_species=";".join(m), member_species_also_in_the_7_species_panel=";".join(m), nearest_equivalent_node_of_the_other_tree=";".join(eq) or "none",
                      is_the_Gar_Mac_ancestor="yes" if n == f7 else "no"))
P1.wr(os.path.join(out, "P4_node_equivalence_2026-12-07.tsv"), nodes, HEAD + ["nodes on the path root -> Gar-Mac ancestor of the two OrthoFinder species trees; N12 of the ASTRAL tree (tree groups) is the same ancestor as N8 here (5 clariid species)"])
cmp_ = []; per = []
for scope, rs in (("all count-eligible copies", lev), ("LG12 row", [r for r in lev if r["copy_id"] in row])):
    for a in p17:
        for b in p7:
            both = [r for r in rs if not HL.is_state(r[col17[a]]) and not HL.is_state(r[col7[b]])]
            pa = HL.partition_of({r["copy_id"]: r[col17[a]] for r in both}); pb = HL.partition_of({r["copy_id"]: r[col7[b]] for r in both})
            na, xa, _ = HL.nesting(both, col17[a], col7[b]); nb, xb, _ = HL.nesting(both, col7[b], col17[a])
            eqv = set(t17[2][a]) & sp7 == set(t7[2][b])
            cmp_.append(dict(scope=scope, node_17=a, node_7=b, nearest_equivalent_nodes="yes" if eqv else "no", n_copies=len(rs), n_copies_with_a_group_in_both=len(both),
                             n_copies_state_in_HOG17r=sum(1 for r in rs if HL.is_state(r[col17[a]])), n_copies_state_in_HOG7=sum(1 for r in rs if HL.is_state(r[col7[b]])),
                             n_HOG17r_groups=na, n_HOG17r_groups_in_more_than_one_HOG7=xa, n_HOG7_groups=nb, n_HOG7_groups_in_more_than_one_HOG17r=xb,
                             n_copies_with_the_same_co_members=sum(1 for c in pa if pa[c] == pb[c]), share_same_co_members=round(sum(1 for c in pa if pa[c] == pb[c]) / len(pa), 4) if pa else "",
                             adjusted_Rand_index=round(SN.adjusted_rand([r[col17[a]] for r in both], [r[col7[b]] for r in both]), 4) if len(both) > 1 else ""))
    # per copy at the focal nodes
for r in lev:
    per.append(dict(copy_id=r["copy_id"], hap=r["hap"], on_LG12_row="yes" if r["copy_id"] in row else "no", OG_17_species_run=r["OG"], OG_7_species_run=r["HOG7_orthogroup_of_the_7_species_run"],
                    **{f"reconstructed_17sp_HOG_{n}": r[col17[n]] for n in p17}, **{f"original_7sp_HOG_{n}": r[col7[n]] for n in p7},
                    reconstructed_HOG_would_split_only_at_support_below_0_5=r.get("HOG17r_would_split_only_at_support_below_0.5", ""), reconstructed_HOG_split_holds_at_support_0_2=r.get("HOG17r_split_holds_at_support_0.2", "")))
P1.wr(os.path.join(out, "P4_HOG_layers_comparison_by_node_pair_2026-12-07.tsv"), cmp_, HEAD + ["one row per scope x node of the 17-species tree x node of the 7-species tree; 'same co-members' = the copy has the same set of co-members (matched copies) in the two layers",
        "LG12 row: every HOG17r group of the row is its whole 17-species orthogroup and every HOG7 group its whole 7-species orthogroup, and the orthogroups of the two runs map one to one on the row (table P4_orthogroup_mapping_between_runs). "
        "The 100 % of the LG12 rows is therefore agreement between the orthogroups of two OrthoFinder runs; it carries no information at the level of a node {definition}."])
P1.wr(os.path.join(out, "P4_HOG_layers_per_copy_2026-12-07.tsv"), per, HEAD + ["one row per count-eligible copy: every level of both HOG layers, side by side"])
# orthogroup level: how the two clusterings relate (the HOG layers inherit this)
oc = collections.Counter((r["OG"], r["HOG7_orthogroup_of_the_7_species_run"]) for r in lev if not HL.is_state(r["OG"]) and not HL.is_state(r["HOG7_orthogroup_of_the_7_species_run"]))
om = []
for (a, b), n in sorted(oc.items(), key=lambda kv: (-kv[1], kv[0])):
    x = [r for r in lev if r["OG"] == a and r["HOG7_orthogroup_of_the_7_species_run"] == b]
    om.append(dict(orthogroup_17_species_run=a, orthogroup_7_species_run=b, n_count_eligible_copies=n, n_Gar=sum(r["hap"] == "Gar" for r in x), n_Mac=sum(r["hap"] == "Mac" for r in x), n_on_LG12_row=sum(r["copy_id"] in row for r in x),
                   is_one_of_the_pair="yes" if a in ("OG0000412", "OG0000177") else "no"))
P1.wr(os.path.join(out, "P4_orthogroup_mapping_between_runs_2026-12-07.tsv"), om, HEAD + ["count-eligible copies with an orthogroup in both runs, by orthogroup of the 17-species run and orthogroup of the 7-species run.",
      "The 7-species run, made independently of the 17-species run, also places the Gar copies of OG0000412 and the Mac copies of OG0000177 in two different orthogroups (see the rows marked is_one_of_the_pair). "
      "Two runs of one method agreeing is not independent evidence that the split is biological; 'OrthoFinder split one lineage' stays a hypothesis."])
a2b = collections.defaultdict(set); b2a = collections.defaultdict(set)
for (a, b), n in oc.items():
    a2b[a].add(b); b2a[b].add(a)
print("orthogroups 17 sp:", len(a2b), "in more than one 7-sp orthogroup:", sum(len(v) > 1 for v in a2b.values()), "| orthogroups 7 sp:", len(b2a), "holding more than one 17-sp orthogroup:", sum(len(v) > 1 for v in b2a.values()))
for og in ("OG0000412", "OG0000177"):
    print(og, "-> 7-species orthogroups", {b: n for (a, b), n in oc.items() if a == og})
for r in cmp_:
    if r["nearest_equivalent_nodes"] == "yes":
        print(r["scope"][:10], r["node_17"], r["node_7"], "both", r["n_copies_with_a_group_in_both"], "| 17r groups", r["n_HOG17r_groups"], "split over 7:", r["n_HOG17r_groups_in_more_than_one_HOG7"], "| 7 groups", r["n_HOG7_groups"], "split over 17r:", r["n_HOG7_groups_in_more_than_one_HOG17r"],
              "| same co-members", r["n_copies_with_the_same_co_members"], r["share_same_co_members"], "ARI", r["adjusted_Rand_index"])
for n in nodes:
    print(n["tree"][:10], n["node"], n["n_member_species"], "eq:", n["nearest_equivalent_node_of_the_other_tree"])
