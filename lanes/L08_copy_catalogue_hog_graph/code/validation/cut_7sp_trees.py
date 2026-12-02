"""Cuts, for the two pilot families, the 7-species OrthoFinder per-bin RESOLVED gene trees (MAFFT + FastTree, the only OrthoFinder
resolved trees on disk; L13 HOG_METHODOLOGY section 4), the N2 HOG rows of the same bin orthogroups and the bin species trees
(read-only) into fixtures/family_<x>/:  resolved_genetrees_7sp.cut.tsv, hogs_7sp_bins.cut.tsv, species_trees_7sp_bins.cut.tsv.
A bin orthogroup is cut when it holds the panel protein of a supported candidate or of a leaf of an existing family tree.
Bin orthogroup ids are local to a bin (each bin was re-clustered and has its own species tree): rows are keyed by (bin, orthogroup).
Run once:  python -B validation/cut_7sp_trees.py       (cost: 5 orthogroup tables + 5 x 6 HOG tables read once; < 1 min)
"""
import csv, hashlib, os, sys
sys.dont_write_bytecode = True
csv.field_size_limit(1 << 30)
HERE = os.path.dirname(os.path.abspath(__file__)); CODE = os.path.dirname(HERE); FIX = os.path.join(CODE, "fixtures")
BINS = r"F:\data\Siluriformes_comparative_v1.0\_orthofinder_galaxy_7sp_bins_2026-10-28\results"
TI = os.path.join(os.path.dirname(CODE), "RESULTS", "tree_inputs_TRIM_CTL_2026-11-29")


def rows(p):
    with open(p, encoding="utf-8", newline="") as f:
        return list(csv.DictReader((l for l in f if not l.startswith("#")), delimiter="\t"))


def md5(p):
    with open(p, "rb") as f:
        return hashlib.md5(f.read()).hexdigest()


def main():
    sys.path.insert(0, CODE); from gfcgraph import families as FAMREG          # 0.7.2 (L58): --family ID[,ID]; default = the default families (TRIM, CTL); candidates table from the folder of the family definition
    A = FAMREG.script_args("cut_7sp_trees.py", flags=("--overwrite",))        # 0.7.3: strict command line; an existing cut is not rewritten without --overwrite
    FAMREG.refuse_overwrite([os.path.join(FIX, FAMREG.get(f)["fixture"], "resolved_genetrees_7sp.cut.tsv") for f in A.family_ids], A.overwrite, "the 7-species tree cut of a frozen fixture"); FAMREG.preflight(A.family_ids, "cut_7sp_trees", memory=False)
    for fam, name in [(FAMREG.get(f)["fixture"], f) for f in A.family_ids]:
        TI = FAMREG.results_dir(name, "tree_inputs")
        d = os.path.join(FIX, fam); want = set()
        for r in rows(os.path.join(TI, f"{name}_candidates.tsv")):
            if r["seq_id"] and (r["membership_state"] == "supported" or r["leaf_of_existing_trees"]) and not r["seq_id"].startswith("no_protein"):
                want.add(r["seq_id"])
        trees = []; hogs = []; sts = []; src = []
        for b in range(1, 6):
            bd = os.path.join(BINS, f"bin{b}"); ogs = {}
            for r in rows(os.path.join(bd, "orthogroups2.tsv")):
                ids = {x.strip() for k, c in r.items() if k != "Orthogroup" and c for x in c.split(",")}
                if ids & want:
                    ogs[r["Orthogroup"]] = len(ids & want)
            src.append((os.path.join(bd, "orthogroups2.tsv"), f"{len(ogs)} bin orthogroups hold a wanted protein"))
            for og in sorted(ogs):
                p = os.path.join(bd, "resolved_genetrees", f"{og}_tree.newick")
                if os.path.exists(p):
                    with open(p, encoding="utf-8") as f:
                        t = f.read().strip()
                    trees.append(dict(bin=b, bin_orthogroup=og, wanted_proteins=ogs[og], md5=hashlib.md5(t.encode()).hexdigest(), newick=t))
                else:
                    trees.append(dict(bin=b, bin_orthogroup=og, wanted_proteins=ogs[og], md5="", newick=""))      # OrthoFinder writes no tree for fewer than 4 genes
            for lev in ("N0", "N1", "N2", "N3", "N4", "N5"):
                hp = os.path.join(bd, "hogs", f"{lev}.tsv")
                if not os.path.exists(hp):
                    continue
                for r in rows(hp):
                    if r["OG"] in ogs:
                        for k, c in r.items():
                            if k.startswith("bin") and c:
                                for x in c.split(","):
                                    hogs.append(dict(bin=b, level=lev, hog=r["HOG"], bin_orthogroup=r["OG"], gene_tree_parent_clade=r["Gene Tree Parent Clade"], species=k.split("_", 1)[1], gene=x.strip()))
            with open(os.path.join(bd, "species_tree_label.newick"), encoding="utf-8") as f:
                sts.append(dict(bin=b, newick=f.read().strip().replace(f"bin{b}_", "")))
            src.append((os.path.join(bd, "species_tree_label.newick"), "whole file, prefix bin<k>_ removed from the species names"))
            src.append((os.path.join(bd, "resolved_genetrees"), f"{sum(1 for t in trees if t['bin'] == b and t['newick'])} tree files, whole"))
            src.append((os.path.join(bd, "hogs"), "N0-N5 rows of the same bin orthogroups, one row per gene"))
        def w(fn, rs, cols):
            with open(os.path.join(d, fn), "w", encoding="utf-8", newline="") as f:
                x = csv.writer(f, delimiter="\t", lineterminator="\n"); x.writerow(cols)
                for r in rs:
                    x.writerow([r[c] for c in cols])
        w("resolved_genetrees_7sp.cut.tsv", trees, ["bin", "bin_orthogroup", "wanted_proteins", "md5", "newick"])
        w("hogs_7sp_bins.cut.tsv", hogs, ["bin", "level", "hog", "bin_orthogroup", "gene_tree_parent_clade", "species", "gene"])
        w("species_trees_7sp_bins.cut.tsv", sts, ["bin", "newick"])
        with open(os.path.join(d, "SOURCES_7sp_trees.tsv"), "w", encoding="utf-8", newline="") as f:
            f.write("source\tcut\n")
            for p, what in src:
                f.write(f"{p}\t{what}\n")
        print(name, "wanted proteins", len(want), "bin orthogroups", len(trees), "with a tree", sum(1 for t in trees if t["newick"]), "HOG rows", len(hogs))


if __name__ == "__main__":
    main()
