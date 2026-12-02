"""L64 controls: step 3 (b5) for NLR under the code of gfcgraph 0.7.4, written to scratch folders on D: (never the L08 folders).
    python -B d4_b5_NLR_rule_off_control.py off            copy-builder switch OFF: must equal the tables of lane L59 (0.7.3) except for the
                                                           wording of the exclusion reasons (FIX 3) and the leaf ids
    python -B d4_b5_NLR_rule_off_control.py on_fixedneg <nodes_sequences table of the L59 run>
                                                           switch ON, but with the NEG- sample of the L59 run: b5 draws its 300 NEG- proteins with a
                                                           fixed seed from the sorted pool of proteins that are not network nodes, so a network that
                                                           gains one C. gariepinus node draws another sample and gets other NEG- floors. Holding the
                                                           sample fixed shows what rule g alone changes in the subsets.
"""
import csv, os, random, sys
sys.dont_write_bytecode = True
CODE = r"F:\data\_WL_GFC_SD_closure_2026-11-29\L08_copy_catalogue_hog_graph\code"
sys.path.insert(0, CODE); sys.path.insert(0, os.path.join(CODE, "validation"))
import b5_og_network_subsets as B5
B2 = B5.B2

mode = sys.argv[1]; root = rf"D:\_WL_GFC_SD_closure_2026-11-29_data\L64_NLR_b5_control_rule_{mode}"
if mode == "on_fixedneg":
    with open(sys.argv[2], encoding="utf-8", newline="") as f:
        have0 = {r["seq_id"] for r in csv.DictReader((l for l in f if not l.startswith("#")), delimiter="\t")}
    fa = B2.fasta(os.path.join(B2.PANEL, "Clarias_gariepinus.faa")); pool = sorted(x for x in fa if x not in have0 and 100 <= len(fa[x]) <= 1500)
    neg0 = random.Random(B5.NEG_SEED).sample(pool, B5.N_NEG); _load = B5.load_family

    def load_fixed(name, fixture_dir, scratch, flagged=None, canonical_anchor=None):
        g, seqs, neg, dom, dsets, trees, pos, syn, info = _load(name, fixture_dir, scratch, flagged, canonical_anchor)
        nodes = {s["seq_id"] for s in seqs}; keep = [x for x in neg0 if x not in nodes]
        info["NEG"] = f"L64 CONTROL: the NEG- sample of the L59 run ({len(neg0)} proteins drawn for its {len(have0)} nodes), {len(neg0) - len(keep)} of them dropped because they are nodes of this network; the draw of this run shared {len(set(neg) & {'NEG|' + x for x in neg0})} proteins with it"
        print(info["NEG"])
        return g, seqs, {"NEG|" + x: fa[x].rstrip("*") for x in keep}, dom, dsets, trees, pos, syn, info
    B5.load_family = load_fixed
sw = "off" if mode == "off" else "on"
B5.FAMREG.preflight(["NLR"], "L64 b5 control", 1000)
N, s, table = B5.run("NLR", net_dir=os.path.join(root, "og_network"), sub_dir=os.path.join(root, "subsets"), ddir=os.path.join(root, "d"), canonical_anchor=sw)
print("NEG_floors", s["NEG_floors"]); print("revised_changes", s["revised_changes"]); print("groups_in_no_tree", s["groups_in_no_tree"]); print("split_proposals", s["split_proposals"], "pair_proposals", s["pair_proposals"])
print("nodes", s["nodes"], "tree-input subsets", sum(1 for r in table if r["tree_state"] == "tree_input"))
for r in table:
    if r["tree_state"] == "tree_input" and str(r["priority"]).startswith("1"):
        print("  ", r["subset_id"], r["T1_17taxa"], r["T1_13taxa"], "Gar", r["T1_Gar"], "Mac", r["T1_Mac"], "|", r["revised_groups"])
