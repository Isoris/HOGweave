"""Writes the synthetic tree fixture into fixtures/synth_tree/ (attached to the graph of fixtures/synth/config.json).
Deterministic, no real data. Leaf label = Species|id|orthogroup, as in the family trees on disk.

 tree.nwk        unrooted (top node with 3 children), two support values per branch ("SH-aLRT/UFBoot" style)
   group M.a = (G_001,M_001),(G_002,M_002)       POS- one side of a branch
   group M.b = (G_003,M_003),G_007               POS- one side of a branch; M.a + M.b = side of the branch M.ab
   G_005,M_005 sit together, G_004 sits with M_004 elsewhere: group M.c = {gA5, mA5, gA4} is NEG- not one side of any branch
   G_008 -> gA8 (copy in the excluded interval: POS- flagged)       G_010 and G_011 -> gA10 (two leaves, one copy: noted)
   G_999 (not in the bridge), G_zzz (bridge names an unknown gene): NEG- unmapped        G_dup twice: NEG- duplicated label
   Out_1, Out_2: another species (no haplotype of the catalogue): kept as leaves, not mapped, not in the ledger
 tree_reordered.nwk   the same tree with children written in another order (split ids must not change)
 bridge.tsv      leaf id -> gene id
 ml_groups.tsv / ml_group_meta.tsv   imported scheme MLFIX with the nesting the "source" states (M.a, M.b in M.ab: agrees with the
                 tree; M.c in M.x together with M.a: does not agree)
 roots.tsv       two alternative roots named by "sources" (kept as attributes; none chosen)
"""
import json, os

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "synth_tree")
os.makedirs(OUT, exist_ok=True)


def w(name, text):
    with open(os.path.join(OUT, name), "w", encoding="utf-8", newline="\n") as f:
        f.write(text)


def tsv(name, header, rows):
    w(name, "\t".join(header) + "\n" + "".join("\t".join(str(x) for x in r) + "\n" for r in rows))


g = lambda i: f"Fix_gar|G_{i}|OG0000001:0.1"
m = lambda i: f"Fix_mac|M_{i}|OG0000001:0.1"
Ma = f"(({g('001')},{m('001')})95.0/100:0.05,({g('002')},{m('002')})90.1/99:0.05)88/97:0.1"
Mb = f"(({g('003')},{m('003')})99/100:0.05,{g('007')})85/96:0.1"
rest = f"(({g('005')},{m('005')})70/80:0.05,({g('006')},{g('008')})60/70:0.05)50/60:0.1"
far = f"(({g('004')},{m('004')})75/85:0.05,(({g('010')},{g('011')})65/75:0.02,({g('999')},({g('zzz')},({g('dup')},{g('dup')})10/20:0.01)15/25:0.01)20/30:0.01)25/35:0.02)30/40:0.2"
w("tree.nwk", f"(Fix_out|Out_1|OG0000001:0.5,(({Ma},{Mb})80/90:0.1,{rest})40/50:0.1,({far},Fix_out|Out_2|OG0000001:0.4)33/44:0.1);\n")
w("tree_reordered.nwk", f"(({far},Fix_out|Out_2|OG0000001:0.4)33/44:0.1,({rest},({Mb},{Ma})80/90:0.1)40/50:0.1,Fix_out|Out_1|OG0000001:0.5);\n")
tsv("bridge.tsv", ["leaf_id", "gene"], [(f"G_{i:03d}", f"gA{i}") for i in (1, 2, 3, 4, 5, 6, 7, 8, 10)] + [("G_011", "gA10"), ("G_zzz", "gZZ"), ("G_dup", "gA9")]
    + [(f"M_{i:03d}", f"mA{i}") for i in (1, 2, 3, 4, 5)])
grp = [("Gar", "gA1", "M.a"), ("Gar", "gA2", "M.a"), ("Mac", "mA1", "M.a"), ("Mac", "mA2", "M.a"), ("Gar", "gA3", "M.b"), ("Gar", "gA7", "M.b"), ("Mac", "mA3", "M.b"),
       ("Gar", "gA5", "M.c"), ("Mac", "mA5", "M.c"), ("Gar", "gA4", "M.c"), ("Mac", "mA4", "M.res"), ("Mac", "mA6", "M.res"), ("Gar", "gA6", "M.d"), ("Gar", "gA8", "M.d")]
tsv("ml_groups.tsv", ["hap", "gid", "hog"], grp)
tsv("ml_group_meta.tsv", ["hog", "parent_hog", "kind", "level", "tree_id"], [
    ("M.a", "M.ab", "tree_clade", "L2", "T_fix"), ("M.b", "M.ab", "tree_clade", "L2", "T_fix"), ("M.ab", "", "tree_clade", "L1", "T_fix"),
    ("M.c", "M.x", "tree_clade", "L2", "T_fix"), ("M.x", "", "tree_clade", "L1", "T_fix"), ("M.res", "", "residual_clade", "L2", "T_fix"), ("M.d", "", "tree_clade", "L2", "T_fix")])
tsv("roots.tsv", ["tree", "root_rule", "n_tied_roots", "root_note"], [("T_fix", "fewest duplications", 3, "three tied edges, first kept by the source"),
                                                                      ("T_fix", "outgroup Fix_out", 1, "Out_1 + Out_2 not one side of a branch"), ("T_other", "midpoint", 1, "")])
mapping = {"trees": [{"tree_id": "T_fix", "file": "tree.nwk", "source_lane": "FIX-tree", "method_label": "fixture ML tree", "support_labels": ["SH-aLRT", "UFBoot"],
                      "leaf": {"sep": "|", "species": 0, "id": 1, "og": 2}, "hap_of_species": {"Fix_gar": "Gar", "Fix_mac": "Mac"},
                      "bridge": {"file": "bridge.tsv", "from": "leaf_id", "to": "gene"}, "rooting_as_given": "unrooted ML tree",
                      "alternative_roots": {"file": "roots.tsv", "where": {"tree": "T_fix"}, "keep": ["root_rule", "n_tied_roots", "root_note"]}}],
           "scheme_tree_checks": [{"scheme": "MLFIX", "tree": "T_fix", "anchor": True}]}
w("mapping.json", json.dumps(mapping, indent=1) + "\n")
print("tree fixture written to", OUT)
