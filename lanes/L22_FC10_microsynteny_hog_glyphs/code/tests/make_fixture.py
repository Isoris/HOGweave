"""Synthetic fixture of order F-C10 (family SYN): a locus pair with KNOWN groups. Not data; every value is planted.

Cgar C_gar_LG01 (forward) and Cmac C_mac_LG01, where the neighbours run in the opposite order (the Cmac track must be reversed).
Planted cases: three groups (G1 3 + 2 copies, G2 2 + 2, G3 2 + 1 and one dispersed Cgar copy on LG02), one single-copy group,
one copy whose group depends on the root, one subset whose level is not assessable, one copy pending (tree input, no
assignment file), one copy not eligible for a tree, one rejected candidate (never drawn), a pseudogene record, an unannotated
candidate, eight Cgar copies 6 kb apart (staggering), one supported one-to-one pair per flank gene, one unsupported one-to-one
pair, one gene-based pair between two family copies and one copy with two gene-based partners (ambiguous)."""
import os, gzip
import pandas as pd

GAR, MAC = "C_gar_LG01", "C_mac_LG01"
SCHEME = "MLREC|SYN_S01~00000000|every_root_of_the_ensemble|species_overlap|s80+95"


def make(root, crowd=8):
    os.makedirs(root, exist_ok=True); B = os.path.join(root, "assign"); rec = os.path.join(B, "RUN_OF_RECORD_synthetic"); tst = os.path.join(B, "B4fix_SYN_S02")
    for d in (rec, tst):
        os.makedirs(d, exist_ok=True)
    # ---- neighbours: 6 flank genes each side + 2 inside the cluster; Cmac in the opposite order
    genes = {"Gar": [], "Mac": []}; oto = []
    gpos = [100_000 + 40_000 * i for i in range(6)] + [520_000, 700_000] + [900_000 + 40_000 * i for i in range(6)]
    for i, s in enumerate(gpos):
        name = f"nbr{i + 1}" if i != 3 else "LOC900004"
        genes["Gar"].append((GAR, s, s + 12_000, "+" if i % 2 else "-", f"g{name}", name, "synthetic neighbour protein of the fixture" if i == 3 else ""))
        ms = 2_300_000 - s; mstr = "-" if i % 2 else "+"
        genes["Mac"].append((MAC, ms, ms + 12_000, mstr, f"m{name}", name, ""))
        oto.append(dict(gar_id=f"Cg_{i}", mac_id=f"Cm_{i}", gar_chrom=GAR, gar_start=s, gar_end=s + 12_000, gar_strand="+", mac_chrom=MAC, mac_start=ms, mac_end=ms + 12_000, mac_strand=mstr,
                        class_W5="supported", pos_class_W5="position-supported" if i != 12 else "neighbourhood-supported, position-discordant"))
    genes["Gar"].append(("C_gar_LG02", 4_000_000, 4_010_000, "+", "gfar", "far1", ""))
    for h in genes:
        pd.DataFrame(genes[h], columns="chrom start end strand gid base desc".split()).sort_values(["chrom", "start"]).to_csv(os.path.join(root, f"genes_{h}.tsv"), sep="\t", index=False)
    pd.DataFrame(oto).to_csv(os.path.join(root, "oto.tsv.gz"), sep="\t", index=False, compression="gzip")
    # ---- catalogue
    C = []
    def copy(cid, hap, chrom, s, strand="+", cls="annotated protein-coding", state="supported", tree="tree_input", elig=True, subset="SYN_S01", seq=None, reasons=""):
        C.append(dict(copy_id=cid, hap=hap, chrom=chrom, start=s, end=s + 4_000, strand=strand, gene_id=cid.split(":")[1], description="synthetic family member", copy_class=cls, membership_state=state,
                      excluded=False, orthogroup="OGSYN", seq_id=seq or ("S_" + cid.replace(":", "_")), eligible=elig, tree_state=tree, reasons=reasons, _subset=subset))
    g1 = [f"Gar:f{i}" for i in (1, 2, 3)]; g2 = ["Gar:f4", "Gar:f5"]; g3 = ["Gar:f6", "Gar:f7"]
    for i in range(crowd):                                           # crowded copies 6 kb apart: f1 .. f8
        copy(f"Gar:f{i + 1}", "Gar", GAR, 560_000 + 6_000 * i, "+" if i % 2 == 0 else "-")
    copy("Gar:f9", "Gar", GAR, 640_000, "-", cls="pseudogene record", tree="not_in_tree", elig=False, subset="", reasons="no protein sequence (pseudogene record)")
    copy("Gar:f10", "Gar", GAR, 660_000, "+", cls="unannotated candidate", state="candidate", subset="SYN_S03")       # pending
    copy("Gar:f11", "Gar", GAR, 680_000, "+", subset="SYN_S02")                                                       # level not assessable
    copy("Gar:rej1", "Gar", GAR, 600_000, "+", cls="unannotated candidate", state="rejected", tree="not_in_tree", elig=False, subset="")
    copy("Gar:d1", "Gar", "C_gar_LG02", 5_000_000, "+")                                                                # dispersed, in G3
    for j, s in enumerate((1_700_000, 1_690_000, 1_670_000, 1_650_000, 1_630_000, 1_610_000, 1_590_000)):
        copy(f"Mac:f{j + 1}", "Mac", MAC, s, "-" if j % 2 == 0 else "+")
    cat = pd.DataFrame(C); cat.drop(columns="_subset").to_csv(os.path.join(root, "SYN_candidates.tsv"), sep="\t", index=False)
    pd.DataFrame(dict(seq_id=cat.seq_id, copy_id=cat.copy_id, catalogue=True, locus=["LC|SYN|" + ("clusterA" if c == GAR else "clusterB" if c == MAC else "single") for c in cat.chrom])).to_csv(os.path.join(root, "SYN_nodes_sequences.tsv"), sep="\t", index=False)
    lm = cat[cat._subset != ""]; pd.DataFrame(dict(subset_id=lm._subset, leaf_id=lm.copy_id, seq_id=lm.seq_id, copy_id=lm.copy_id)).to_csv(os.path.join(root, "SYN_subset_leaf_map.tsv"), sep="\t", index=False)
    # ---- assignments: the known truth
    truth = {"Gar:f1": "N12.gAAA", "Gar:f2": "N12.gAAA", "Gar:f3": "N12.gAAA", "Mac:f1": "N12.gAAA", "Mac:f2": "N12.gAAA",
             "Gar:f4": "N12.gBBB", "Gar:f5": "N12.gBBB", "Mac:f3": "N12.gBBB", "Mac:f4": "N12.gBBB",
             "Gar:f6": "N12.gCCC", "Gar:f7": "N12.gCCC", "Mac:f5": "N12.gCCC", "Gar:d1": "N12.gCCC",
             "Mac:f6": "N12.gDDD"}                                    # single-copy group
    rows = [dict(subset_id="SYN_S01", copy_id=c, leaf=c, scheme=SCHEME, level="N12", state="assigned", group=g, group_stability="stable", n_alternative_groups=1, group_N0="N0.gROOT") for c, g in truth.items()]
    rows += [dict(subset_id="SYN_S01", copy_id=c, leaf=c, scheme=SCHEME, level="N12", state="unresolved_by_root", group="", group_stability="", n_alternative_groups=3, group_N0="N0.gROOT") for c in ("Gar:f8", "Mac:f7")]
    hdr = "# synthetic fixture\n"
    def w(path, df):
        with open(path, "w", encoding="utf-8", newline="") as f:
            f.write(hdr); df.to_csv(f, sep="\t", index=False)
    w(os.path.join(rec, "B4_copies_SYN.tsv"), pd.DataFrame(rows))
    w(os.path.join(rec, "B4_stability_groups_SYN.tsv"), pd.DataFrame([dict(subset_id="SYN_S01", level="N12", group="Gx", n_members=5, state="stable", overall_score=1.0, root_score=1.0, topology_score=1.0, panel_score=1.0, repertoire_score=1.0,
                                                                         members="Gar:f1;Gar:f2;Gar:f3;Mac:f1;Mac:f2")]))
    w(os.path.join(tst, "B4_copies_SYN.tsv"), pd.DataFrame([dict(subset_id="SYN_S02", copy_id="Gar:f11", leaf="Gar:f11", scheme=SCHEME.replace("S01", "S02"), level="N0", state="assigned", group="N0.gZZZ", group_stability="stable", n_alternative_groups=1, group_N12="NOT_ASSESSABLE")]))
    w(os.path.join(tst, "B4_level_assessability_SYN.tsv"), pd.DataFrame([dict(subset_id="SYN_S02", configuration="ML|all_taxa_of_the_tree|all_leaves (the tree as delivered)", level_requested="N12", state="NOT_ASSESSABLE", node_used="", reason="planted")]))
    # ---- gene-based pairs between family copies: f6 - Mac f5 (one partner each); f4 with two partners (ambiguous)
    e = [("S_Gar_f6", "S_Mac_f5"), ("S_Gar_f4", "S_Mac_f3"), ("S_Gar_f4", "S_Mac_f4")]
    pd.DataFrame([dict(seq_a=a, seq_b=b, og_a="OGSYN", og_b="OGSYN", kind="genespace_pangene", detail="planted", rank_distance="") for a, b in e]).to_csv(os.path.join(root, "pos.tsv.gz"), sep="\t", index=False, compression="gzip")
    pd.DataFrame([dict(haplotype="Gar", group_id="SDG1", copy_id="SDG1_c01", chrom=GAR, start=575_000, end=590_000, pair_ends=1), dict(haplotype="Mac", group_id="SDG2", copy_id="SDG2_c01", chrom="C_mac_LG09", start=1, end=9, pair_ends=1)]).to_csv(os.path.join(root, "sd.tsv"), sep="\t", index=False)
    return dict(catalogue=os.path.join(root, "SYN_candidates.tsv"), nodes=os.path.join(root, "SYN_nodes_sequences.tsv"), position_edges=os.path.join(root, "pos.tsv.gz"), leaf_map=os.path.join(root, "SYN_subset_leaf_map.tsv"),
                assignment_root=B, assignment_run="", oto_pairs=os.path.join(root, "oto.tsv.gz"), oto_position=os.path.join(root, "none.tsv"), sd_copies=os.path.join(root, "sd.tsv"),
                genes_Gar=os.path.join(root, "genes_Gar.tsv"), genes_Mac=os.path.join(root, "genes_Mac.tsv"), gene_cache=os.path.join(root, "cache"), legacy_clusters="", legacy_flanks="", cluster_pairs="", clusters="",
                results=os.path.join(root, "RESULTS"))


EXPECTED_STATUS = {"Gar:f1": "assigned", "Gar:f2": "assigned", "Gar:f3": "assigned", "Gar:f4": "assigned", "Gar:f5": "assigned", "Gar:f6": "assigned", "Gar:f7": "assigned", "Gar:f8": "unresolved_by_root",
                   "Gar:f9": "not_tree_eligible", "Gar:f10": "assignment_pending", "Gar:f11": "level_not_assessable", "Gar:d1": "assigned",
                   "Mac:f1": "assigned", "Mac:f2": "assigned", "Mac:f3": "assigned", "Mac:f4": "assigned", "Mac:f5": "assigned", "Mac:f6": "residual_singleton", "Mac:f7": "unresolved_by_root"}
