"""Writes the synthetic reconciliation fixture into fixtures/synth_reconcile/ (attached to the graph of fixtures/synth).
Deterministic, no real data. A gene family with a PLANTED history on the species tree (((Fix_gar,Fix_mac)NX,Fix_sis)NY,Fix_out)NR:

  duplication before NR  -> lineages A and B
  A: duplication before NY -> A1, A2
     A1 = ((G_001,G_002),M_001),S_a1      a Gar-only duplication (after the split NX)
     A2 = ((G_003,M_003),(G_004,M_004)),S_a2   the inner duplication has support 30: NOT supported
  B: a duplication between NY and NX -> (G_005,M_005) and (G_006,M_002); then S_b; then O_b

 truth at NX (supported): {gA1,gA2,mA1} {gA5,mA5} {gA6,mA2} and one residual group {gA3,mA3,gA4,mA4} (unsupported duplication inside)
 truth at NY: {A1} {A2} {B without O_b}; every NX group lies inside one NY group.

 tree_rooted.nwk    the planted tree with its root (top node with 2 children)
 tree_unrooted.nwk  the same tree written unrooted (top node with 3 children): a root must be given
 species_tree.nwk, bridge.tsv (leaf id -> gene of the synthetic graph), truth_NX.tsv
 other_scheme.tsv   an "independent method" whose groups conflict with the tree: O.1 merges two tree groups, O.2 cuts across two
 Copies of the family that are NOT leaves: gA7, gA10, mA6, the fragment copy, the Mac candidate (must stay unresolved).
"""
import os

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "synth_reconcile")
os.makedirs(OUT, exist_ok=True)


def w(name, text):
    with open(os.path.join(OUT, name), "w", encoding="utf-8", newline="\n") as f:
        f.write(text)


def tsv(name, header, rows):
    w(name, "\t".join(header) + "\n" + "".join("\t".join(str(x) for x in r) + "\n" for r in rows))


L = lambda sp, i: f"Fix_{sp}|{i}|OG0000001:0.1"
A1 = f"((({L('gar', 'G_001')},{L('gar', 'G_002')})90/99:0.05,{L('mac', 'M_001')})95/100:0.1,{L('sis', 'S_a1')})99/100:0.2"
A2 = f"((({L('gar', 'G_003')},{L('mac', 'M_003')})95/100:0.05,({L('gar', 'G_004')},{L('mac', 'M_004')})96/100:0.05)30/40:0.1,{L('sis', 'S_a2')})97/100:0.2"
Bc = f"((({L('gar', 'G_005')},{L('mac', 'M_005')})93/100:0.05,({L('gar', 'G_006')},{L('mac', 'M_002')})94/100:0.05)92/100:0.1,{L('sis', 'S_b')})91/100:0.2"
B = f"({Bc},{L('out', 'O_b')})90/100:0.3"
w("tree_rooted.nwk", f"(({A1},{A2})98/100:0.3,{B});\n")
w("tree_unrooted.nwk", f"({A1},{A2},{B});\n")
w("species_tree.nwk", "(((Fix_gar,Fix_mac)NX,Fix_sis)NY,Fix_out)NR;\n")
tsv("bridge.tsv", ["leaf_id", "gene"], [(f"G_00{i}", f"gA{i}") for i in range(1, 7)] + [(f"M_00{i}", f"mA{i}") for i in range(1, 6)])
tsv("truth_NX.tsv", ["group", "kind", "copies"], [("T1", "hog", "Gar:gA1;Gar:gA2;Mac:mA1"), ("T2", "hog", "Gar:gA5;Mac:mA5"), ("T3", "hog", "Gar:gA6;Mac:mA2"),
                                                   ("T4", "residual", "Gar:gA3;Gar:gA4;Mac:mA3;Mac:mA4")])
tsv("other_scheme.tsv", ["hap", "gid", "hog"], [("Gar", "gA1", "O.1"), ("Gar", "gA2", "O.1"), ("Mac", "mA1", "O.1"), ("Gar", "gA3", "O.1"), ("Mac", "mA3", "O.1"),
                                               ("Gar", "gA4", "O.4"), ("Mac", "mA4", "O.4"), ("Gar", "gA5", "O.2"), ("Mac", "mA5", "O.2"), ("Gar", "gA6", "O.2"),
                                               ("Mac", "mA2", "O.3"), ("Gar", "gA7", "O.5")])
print("reconciliation fixture written to", OUT)
