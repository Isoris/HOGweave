"""B6 (addendum 5, items I20-I23; registry AUTH.OGHOG.I001 / I002 / I003 / I006): open items of the L13 inventory decisions.

  (a) 7-species OrthoFinder RESOLVED gene trees of the two families (frozen cut), reconciled with the SAME code at the node that
      holds the four Clarias, compared tree against tree with the build-2 ML groups, with OrthoFinder's own N-level HOGs of the
      same trees (grouping method alone) and with the DendroBLAST N2 HOGs. Every comparison passes the node-equivalence check.
  (b) disagreement by cause: repertoire membership / taxon sampling / rooting / topology / grouping method, one factor changed at
      a time; "not separable" is written where a comparison changes two things at once.
  (c) GENESPACE identifier crosswalk on the REAL ids of both haplotypes (accepted / rejected with the reason).

    python -B validation/b6_open_items.py [--family TRIM|CTL] [--skip-crosswalk]
Cost (estimated before coding): (a) 30-45 small trees per family, one rooted reading each: seconds. (b) one extra root ensemble
(7-taxon panel) of 10-40 s, the rest from the B1 checkpoints. (c) 2 x 249 MB GFF read + 48,000 ids: under 1 min.
Outputs: RESULTS\\validation_TRIM_CTL_2026-11-29\\B6_*.tsv. Regression / method validation on historical trees; not family results.
"""
import argparse, csv, json, os, sys, time
sys.dont_write_bytecode = True
csv.field_size_limit(1 << 30)
HERE = os.path.dirname(os.path.abspath(__file__)); CODE = os.path.dirname(HERE); sys.path.insert(0, CODE); sys.path.insert(0, HERE)
import gfcgraph as G
from gfcgraph.model import read_tsv, write_tsv
import b1_regression as B1

OUT = B1.OUT; LABEL = B1.LABEL
GS = r"D:\worklines_2026-11-27\W32\genespace_run"
GFF = {h: rf"F:\data\fClaHyb_func_annotation_v1.0\fClaHyb_{h}\fClaHyb_{h}_genes_lifton\fClaHyb_{h}.lifton.gff3" for h in ("Gar", "Mac")}
CLARIAS4 = {"Clarias_dussumieri", "Clarias_fuscus", "Clarias_gariepinus", "Clarias_macrocephalus"}


def core_partition(parts):
    """root-stable groups of an ensemble as a partition (copies whose group changes with the root are left out, not forced)"""
    _, core, _ = B1.always_together(parts)
    return {m: "core%d" % i for i, grp in enumerate(sorted(core, key=lambda s: sorted(s))) for m in grp}


def seven_species(fam):
    """-> (tree rows, partition from our reconciliation of the resolved trees, partition of OrthoFinder's own HOGs at the same node, node binding)"""
    d = fam.dir; pid = {r["panel_protein_id"]: f"{r['hap']}:{r['gene_id']}" for r in read_tsv(os.path.join(d, "protein_ids.cut.tsv"))}
    sts = {r["bin"]: G.SpeciesTree(r["newick"] if r["newick"].endswith(";") else r["newick"] + ";") for r in read_tsv(os.path.join(d, "species_trees_7sp_bins.cut.tsv"))}
    node = {}
    for b, st in sts.items():
        node[b] = next(n for n in st.mask if n not in st.bit and {s for s in st.leaves if st.bit[s] & st.mask[n]} == CLARIAS4)
    def sp_of(lab):
        p = lab.split("_"); return p[1] + "_" + p[2]
    def id_of(lab):
        return "_".join(lab.split("_")[3:])
    rows = []; part = {}
    for r in read_tsv(os.path.join(d, "resolved_genetrees_7sp.cut.tsv")):
        if not r["newick"]:
            rows.append(dict(bin=r["bin"], bin_orthogroup=r["bin_orthogroup"], state="no tree file (OrthoFinder writes none for fewer than 4 genes)")); continue
        st = sts[r["bin"]]; gt = G.gene_tree_from_newick(r["newick"], species_of=sp_of)
        try:
            key, root = G.roots(gt, st, "given")[0]
        except G.RootError as e:
            rows.append(dict(bin=r["bin"], bin_orthogroup=r["bin_orthogroup"], state="root not applicable: " + str(e), leaves=len(gt.leaf))); continue
        R = G.Rooted(gt, st, root, "species_overlap", None, 0); calls = [n["call"] for n in R.node_table()]
        p = G.partition_of(R, node[r["bin"]], lambda i: pid.get(id_of(gt.label[i])))
        for c, grp in p.items():
            part[c] = f"bin{r['bin']}|{r['bin_orthogroup']}|{grp}"
        rows.append(dict(bin=r["bin"], bin_orthogroup=r["bin_orthogroup"], state="reconciled (root as given by OrthoFinder; no support values in the file: no threshold, explicit)", leaves=len(gt.leaf),
                         gar_leaves=sum(1 for s in gt.leaf.values() if s == "Clarias_gariepinus"), mac_leaves=sum(1 for s in gt.leaf.values() if s == "Clarias_macrocephalus"),
                         node=node[r["bin"]], duplications=calls.count("duplication"), groups_at_node=len(set(p.values())), catalogue_copies=len(p), tree_md5=r["md5"]))
    hog = {}
    for r in read_tsv(os.path.join(d, "hogs_7sp_bins.cut.tsv")):
        if r["level"] == node[r["bin"]] and r["gene"] in pid:
            hog[pid[r["gene"]]] = f"bin{r['bin']}|{r['hog']}"
    b1 = next(iter(sorted(sts)))
    nb = G.node_binding(sts[b1], node[b1], label="7-species per-bin resolved trees, node of the four Clarias")
    return rows, part, hog, nb


def cmp_row(cause, comparison, held_equal, A, na, Bp, nb, name_a, name_b, separable="yes"):
    try:
        s, rows = G.compare_partitions_at_nodes(A, na, Bp, nb, name_a, name_b)
    except ValueError as e:
        return dict(cause=cause, comparison=comparison, held_equal=held_equal, node_equivalence="REFUSED: " + str(e), separable=separable)
    ex = [f"{a}+{b} together only in A" for a, b in s["pairs_only_a"][:2]] + [f"{a}+{b} together only in B" for a, b in s["pairs_only_b"][:2]]
    return dict(cause=cause, comparison=comparison, held_equal=held_equal, scheme_a=name_a, scheme_b=name_b, node_a=s["node_a"], node_b=s["node_b"], node_equivalence=s["node_equivalence"],
                copies_a=s["members_a"], copies_b=s["members_b"], shared_copies=s["shared_members"], copies_only_in_a=s["copies_only_in_a"], copies_only_in_b=s["copies_only_in_b"],
                groups_a=s["groups_a"], groups_b=s["groups_b"], pairs_together_a=s["pairs_together_a"], pairs_together_b=s["pairs_together_b"], pairs_together_both=s["pairs_together_both"],
                pairs_affected=s["pairs_together_a"] + s["pairs_together_b"] - 2 * s["pairs_together_both"], groups_of_a_not_identical_in_b=s["groups_a"] - s["groups_identical"],
                groups_incompatible=s["groups_incompatible_a"], examples="; ".join(ex), separable=separable)


def run(name, out=OUT):
    t0 = time.time(); B1.run(name, out); st = B1.run.state; fam, S, Bn, old, core, schemes, nodes, base = (st[k] for k in ("fam", "S", "B", "old", "core_part", "schemes", "nodes", "base"))
    F = fam.F; c = F["carrier"]; nb = Bn[base["tag"]]; HC = [80, 95]
    # ---- (a) 7-species resolved trees
    trows, p7, phog, n7 = seven_species(fam)
    write_tsv(os.path.join(out, f"B6_7sp_resolved_trees_{name}.tsv"), trows, ["bin", "bin_orthogroup", "state", "leaves", "gar_leaves", "mac_leaves", "node", "duplications", "groups_at_node", "catalogue_copies", "tree_md5"],
              LABEL + "\n7-species OrthoFinder per-bin resolved gene trees (MAFFT + FastTree) of the family, reconciled here at the node of the four Clarias. Bin orthogroup ids are local to a bin.")
    ofn2 = "OrthoFinder 7-species N2 HOG (independent method)"; comp = []
    A = "root-stable groups, base setting (build-2 ML tree, N12, 80 / 95)"; T7 = "7-species resolved trees reconciled here (node of the four Clarias)"
    comp.append(cmp_row("tree against tree", "build-2 ML family tree vs 7-species OrthoFinder resolved trees, both reconciled by this code", "reconciliation code and rule", core, nb, p7, n7, A, T7,
                        "not separable: alignment, tree method, taxon panel (17 vs 7) and support rule all differ"))
    comp.append(cmp_row("grouping method (same trees)", "this code vs OrthoFinder's own HOGs, on the SAME resolved trees and node", "trees, root, taxa, node", p7, n7, phog, n7, T7, "OrthoFinder per-bin HOGs at the same node"))
    comp.append(cmp_row("tree method inside OrthoFinder", "per-bin MSA resolved trees vs DendroBLAST N2 HOGs (L13 table)", "taxa, node; clustering differs per bin", p7, n7, schemes[ofn2], B1.NODE_OF7_N2, T7, ofn2,
                        "not separable: tree method and orthogroup clustering (per bin vs global) both differ"))
    for sname, sp in schemes.items():
        comp.append(cmp_row("scheme comparison of B1", "as B1_scheme_comparison, through the node check", "", core, nb, sp, nodes[sname], A, sname, "see the cause table"))
    cols = ["cause", "comparison", "held_equal", "scheme_a", "scheme_b", "node_a", "node_b", "node_equivalence", "copies_a", "copies_b", "shared_copies", "copies_only_in_a", "copies_only_in_b", "groups_a", "groups_b",
            "pairs_together_a", "pairs_together_b", "pairs_together_both", "pairs_affected", "groups_of_a_not_identical_in_b", "groups_incompatible", "examples", "separable"]
    write_tsv(os.path.join(out, f"B6_scheme_comparison_at_nodes_{name}.tsv"), comp, cols, LABEL + "\nEvery scheme comparison produced so far, each allowed only after the node-equivalence check (taxa below both nodes equal on the taxa both schemes sample). Shared-copy universe written per row.")
    # ---- (b) disagreement by cause: one factor at a time
    rows = []; ref = schemes[ofn2]
    tot = cmp_row("TOTAL (reference pair)", "build-2 ML root-stable groups vs OrthoFinder 7-species N2 HOGs", "nothing: all causes together", core, nb, ref, B1.NODE_OF7_N2, A, ofn2, "the causes below are not additive")
    rows.append(tot)
    inA = set(core); inB = set(ref); pa = {(a, b) for g_ in _groups(core).values() for a in g_ for b in g_ if a < b}
    rows.append(dict(cause="repertoire membership", comparison="copies present in one scheme only", held_equal="-", scheme_a=A, scheme_b=ofn2, copies_a=len(inA), copies_b=len(inB), shared_copies=len(inA & inB),
                     copies_only_in_a=len(inA - inB), copies_only_in_b=len(inB - inA), pairs_together_a=len(pa), pairs_affected=sum(1 for a, b in pa if a not in inB or b not in inB),
                     examples="; ".join(sorted(inA - inB)[:3]) + (" | only in B: " + "; ".join(sorted(inB - inA)[:3]) if inB - inA else ""),
                     separable="yes: these pairs cannot be compared at all (pairs_affected = pairs of A with a copy absent from B); copies of B absent from the tree are " + str(len(inB - inA))))
    seven = [s for s in G.SpeciesTree(fam.astral_c).leaves if s not in B1.SEVEN]
    e7 = B1.ensemble(fam, tag="panel__7taxa_of_the_OrthoFinder_run", tree=c, species_tree=fam.astral_c, level="N12", roots=["min_dup", "midpoint"], min_support=HC, drop_species=seven)
    n7b = B1.binding(fam, c, fam.astral_c, "N12", drop_species=seven)
    rows.append(cmp_row("taxon sampling", "build-2 ML tree: 17 taxa vs the same tree pruned to the 7 taxa of the OrthoFinder run", "tree, rule, support, level", core, nb, core_partition(e7["parts"]), n7b, A, "same, 7 taxa"))
    e13 = S["panel__13taxa_MAIN13_Clariidae"]
    rows.append(cmp_row("taxon sampling", "build-2 ML tree: 17 taxa vs 13 taxa (projected proteomes removed)", "tree, rule, support", core, nb, core_partition(e13["parts"]), Bn["panel__13taxa_MAIN13_Clariidae"], A, "same, 13 taxa (WL05 topology)",
                        "not separable from the species-tree topology (ASTRAL vs WL05 MAIN13); B1 shows the species tree alone changes nothing"))
    parts = base["parts"]; some = set(); allp = None
    for p in parts.values():
        pr = {(a, b) for g_ in _groups(p).values() for a in g_ for b in g_ if a < b}; some |= pr; allp = pr if allp is None else allp & pr
    rows.append(dict(cause="rooting", comparison=f"{len(parts)} roots of the base ensemble (all tied fewest-duplication roots + midpoint + outgroup where applicable)", held_equal="tree, taxa, rule, support, level",
                     scheme_a="pairs together under at least one root", scheme_b="pairs together under every root", shared_copies=len(next(iter(parts.values()))), pairs_together_a=len(some), pairs_together_b=len(allp),
                     pairs_together_both=len(allp), pairs_affected=len(some - allp), groups_of_a_not_identical_in_b="", examples="; ".join(f"{a}+{b}" for a, b in sorted(some - allp)[:3]),
                     separable="yes", node_equivalence="same node"))
    la = S["root__loss_aware_only"]
    rows.append(cmp_row("rooting", "all roots of the base ensemble vs the loss-aware roots only (fewest duplications, then fewest losses)", "tree, taxa, rule, support, level", core, nb, core_partition(la["parts"]), Bn["root__loss_aware_only"], A, f"loss-aware roots ({len(la['parts'])})"))
    if "tree__b2_GFC003_consensus__ufb95" in S:
        rows.append(cmp_row("topology", "build-2 ML tree vs build-2 UFBoot consensus tree, both read with UFBoot >= 95", "alignment, taxa, rule, support rule, level",
                            core_partition(S["support__ufb95_only"]["parts"]), Bn["support__ufb95_only"], core_partition(S["tree__b2_GFC003_consensus__ufb95"]["parts"]), Bn["tree__b2_GFC003_consensus__ufb95"],
                            "ML tree (UFBoot >= 95)", "consensus tree (UFBoot >= 95)"))
    rows.append(cmp_row("topology", "build-2 tree vs build-1 tree, both read with SH-aLRT >= 80", "alignment, taxa, rule, support rule, level", core_partition(S["support__sh80_only"]["parts"]), Bn["support__sh80_only"],
                        core_partition(S["tree__build1_sh80"]["parts"]), Bn["tree__build1_sh80"], "build 2 (SH-aLRT >= 80)", "build 1 (SH-aLRT >= 80)",
                        "topology together with substitution model and search (LG+G4 --fast vs ModelFinder): not separable from each other"))
    rows.append(cmp_row("grouping method", "build-1 tree: root-stable groups of this code vs the script-25 groups (pooled over tied roots, smallest daughter set)", "tree, taxa, support (SH-aLRT >= 80), node",
                        core_partition(S["tree__build1_sh80"]["parts"]), Bn["tree__build1_sh80"], old, nodes["build-1 ML groups of scripts 21 + 25 (historical)"], "this code, build 1", "scripts 21 + 25, build 1"))
    rows.append(cmp_row("grouping method", "7-species resolved trees: this code vs OrthoFinder's own HOGs", "trees, root, taxa, node", p7, n7, phog, n7, T7, "OrthoFinder per-bin HOGs"))
    rows.append(cmp_row("grouping method (support rule)", "build-2 tree: SH-aLRT >= 80 and UFBoot >= 95 vs no support threshold", "tree, taxa, rule, level", core, nb, core_partition(S["support__none"]["parts"]), Bn["support__none"], A, "same, no threshold"))
    write_tsv(os.path.join(out, f"B6_disagreement_by_cause_{name}.tsv"), rows, cols,
              LABEL + "\nDisagreement between grouping schemes attributed to ONE cause per row (one factor changed, the others held equal as stated). pairs_affected = pairs of copies grouped together in one scheme and not in the other, on the shared copies. 'separable' says when a row changes more than one thing.")
    return dict(family=name, seconds=round(time.time() - t0, 1), trees_7sp=sum(1 for r in trows if str(r.get("state", "")).startswith("reconciled")), copies_in_7sp_trees=len(p7),
                comparisons=[{k: r.get(k) for k in ("cause", "comparison", "shared_copies", "pairs_together_a", "pairs_together_b", "pairs_together_both", "pairs_affected", "node_equivalence")} for r in comp[:3]],
                causes=[{k: r.get(k) for k in ("cause", "comparison", "shared_copies", "pairs_affected", "groups_of_a_not_identical_in_b", "separable")} for r in rows])


def _groups(p):
    g = {}
    for m, k in p.items():
        g.setdefault(k, set()).add(m)
    return g


def crosswalk(out=OUT):
    """GENESPACE ids of both haplotypes (bed files of the run: id + coordinates) against the current LiftOn gene set (all biotypes)."""
    t0 = time.time(); genes = {}; pre = {"Gar": "fClaHybGar_", "Mac": "fClaHybMac_"}
    for h, p in GFF.items():
        genes[h] = {}
        with open(p, encoding="utf-8", errors="replace") as f:
            for l in f:
                if "\tgene\t" not in l and "\tpseudogene\t" not in l:
                    continue
                c = l.rstrip("\n").split("\t")
                if len(c) < 9 or c[2] not in ("gene", "pseudogene"):
                    continue
                gid = next((x[3:] for x in c[8].split(";") if x.startswith("ID=")), "")
                gid = gid[5:] if gid.startswith("gene-") else gid
                if gid:
                    genes[h][gid] = dict(chrom=c[0], start=int(c[3]), end=int(c[4]))
    orig = []
    for h in ("Gar", "Mac"):
        with open(os.path.join(GS, "bed", f"fClaHyb{h}.bed"), encoding="utf-8") as f:
            for l in f:
                c = l.rstrip("\n").split("\t")
                if len(c) >= 4:
                    orig.append(dict(original_id=c[3], chrom=c[0], start=int(c[1]) + 1, end=int(c[2])))
    rows = G.genespace_id_crosswalk(orig, genes, pre)
    write_tsv(os.path.join(out, "B6_genespace_id_crosswalk_REAL_2026-11-29.tsv.gz".replace(".gz", "")), [r for r in rows if r["status"] == "rejected" or r["rule"].startswith("':'")],
              ["original_id", "hap", "gene_id", "status", "rule", "reason"],
              "GENESPACE identifier crosswalk on the REAL ids (bed files of the W32 run, both haplotypes) against the current LiftOn gene records. Rows shown: every REJECTED id and every id accepted through the ':' or '/' rule; ids accepted as exact matches are counted in the summary file only.")
    from collections import Counter
    summ = []
    for h in ("Gar", "Mac"):
        rs = [r for r in rows if r["hap"] == h]
        for (stt, rule, reason), n in sorted(Counter((r["status"], r["rule"], r["reason"].split(" (")[0].split(":")[0]) for r in rs).items()):
            summ.append(dict(hap=h, status=stt, rule=rule, reason=reason, ids=n, examples="; ".join(r["original_id"] for r in rs if (r["status"], r["rule"], r["reason"].split(" (")[0].split(":")[0]) == (stt, rule, reason))[:200]))
    write_tsv(os.path.join(out, "B6_genespace_id_crosswalk_REAL_summary_2026-11-29.tsv"), summ, ["hap", "status", "rule", "reason", "ids", "examples"],
              f"Summary of the crosswalk: {len(orig)} GENESPACE ids, {sum(len(v) for v in genes.values())} current gene records. Source ids: {GS}\\bed\\fClaHyb<hap>.bed (with coordinates); genes: LiftOn GFF3 (gene and pseudogene features).")
    return dict(ids=len(orig), accepted=sum(1 for r in rows if r["status"] == "accepted"), rejected=sum(1 for r in rows if r["status"] == "rejected"), seconds=round(time.time() - t0, 1), summary=summ)


if __name__ == "__main__":
    ap = argparse.ArgumentParser(); ap.add_argument("--family", choices=sorted(B1.FAM)); ap.add_argument("--skip-crosswalk", action="store_true"); ap.add_argument("--only-crosswalk", action="store_true"); a = ap.parse_args()
    res = {}
    if not a.only_crosswalk:
        for n in ([a.family] if a.family else sorted(B1.FAM)):
            res[n] = run(n); print(json.dumps(res[n], indent=1))
    if not a.skip_crosswalk:
        res["crosswalk"] = crosswalk(); print(json.dumps({k: v for k, v in res["crosswalk"].items() if k != "summary"}))
        for r in res["crosswalk"]["summary"]:
            print("  ", r["hap"], r["status"], r["ids"], "|", r["rule"], "|", r["reason"], "|", r["examples"][:100])
    with open(os.path.join(OUT, "B6_run_info.json"), "w", encoding="utf-8") as f:
        json.dump(res, f, indent=1, default=str)
