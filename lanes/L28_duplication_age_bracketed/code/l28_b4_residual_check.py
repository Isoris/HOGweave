"""Real test trees: how many root-stable N12 groups of the B4 path are 'residual' (an unresolved duplication at or above N12 inside,
i.e. the group may hold more than one ancestral gene) in at least one rooted reading? B4 stores such groups as ordinary hogs with
flags = [] (gfcgraph.b4.process_tree line ~98). Read-only on L08; same root set as B4 (and loss-aware for comparison).
    python -B l28_b4_residual_check.py [--trees-dir DIR] [--date 2026-11-30]
"""
import os, sys, argparse, time
sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import l28_lib as L
from gfcgraph import b4 as B4
RES = os.path.join(os.path.dirname(HERE), "RESULTS")
GM = ("Clarias_gariepinus", "Clarias_macrocephalus")


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--trees-dir", default=None, help="default: the b4_trees folder of the first family (registry)"); ap.add_argument("--date", default="2026-11-30"); ap.add_argument("--families", default=",".join(L.DEFAULT_FAMILIES))
    a = ap.parse_args(); st_full = L.species_tree(); rows = []; t0 = time.time()
    a.trees_dir = a.trees_dir or L.trees_dir(a.families.split(",")[0])
    for fam in a.families.split(","):
        lm = L.read_tsv(os.path.join(L.sub_dir(fam), f"{fam}_subset_leaf_map.tsv"))
        subs = [r["subset_id"] for r in L.read_tsv(os.path.join(L.sub_dir(fam), f"{fam}_subsets.tsv")) if r["tree_state"] == "tree_input"]
        for sid in subs:
            f = os.path.join(a.trees_dir, sid + "_17taxa_T1.treefile")
            if not os.path.exists(f):
                continue
            lab = {r["leaf_id"]: f"{r['species']}|{r['leaf_id']}|{sid}" for r in lm if r["subset_id"] == sid}
            gt = L.R.gene_tree_from_newick(L.relabel(open(f, encoding="utf-8").read(), lab)); taxa = set(gt.leaf.values())
            st, _, _ = L.R.prune_species_tree(st_full, taxa); lv = L.R.resolve_level(st_full, "N12", st, taxa)
            if lv["state"] == L.R.NOT_ASSESSABLE:
                continue
            for ens, specs in (("B4 root set as run", list(B4.DEFAULT_ROOTS) + ([{"outgroup": [L.OUTGROUP]}] if L.OUTGROUP in taxa else [])),
                               ("loss-aware roots", ["min_dup_min_loss"] + ([{"outgroup": [L.OUTGROUP]}] if L.OUTGROUP in taxa else []))):
                parts = []; resid = set(); seen = set()
                for spec in specs:
                    try:
                        rs = L.R.roots(gt, st, spec)
                    except L.R.RootError:
                        continue
                    for key, r in rs:
                        if r in seen:
                            continue
                        seen.add(r)
                        rd = L.R.Rooted(gt, st, r, "species_overlap", L.min_support(), 0)
                        name_of = lambda i: gt.label[i] if gt.leaf[i] in GM else None
                        parts.append(L.R.partition_of(rd, lv["node"], name_of))
                        for g in rd.hogs(lv["node"]):
                            if g["kind"] == "residual":
                                resid |= {frozenset(gt.label[i] for i in g["leaves"] if gt.leaf[i] in GM)}
                core, unres = B4._core(parts)
                rcore = [g for g in core if frozenset(g) in resid]
                rows.append(dict(label="TEST TREES, NOT THE RUN OF RECORD", family=fam, subset_id=sid, root_set=ens, readings=len(parts), root_stable_groups=len(core),
                                 copies_in_groups=sum(len(g) for g in core), copies_unresolved_by_root=len(unres), residual_root_stable_groups=len(rcore),
                                 copies_in_residual_groups=sum(len(g) for g in rcore)))
        print(fam, round(time.time() - t0, 1), flush=True)
    L.write_tsv(os.path.join(RES, f"L28_B4_residual_groups_real_test_trees_{a.date}.tsv"), rows,
                "Root-stable N12 groups of the B4 path (b4._core over the rooted readings) that are 'residual' in Rooted.hogs (an unresolved duplication at or above N12 inside: may hold > 1 ancestral gene). B4 stores them as ordinary groups with no flag. Distinct root edges only (min_dup / min_dup_min_loss duplicates removed; does not change _core).")
    for ens in ("B4 root set as run", "loss-aware roots"):
        X = [r for r in rows if r["root_set"] == ens]
        print(ens, "groups", sum(r["root_stable_groups"] for r in X), "copies", sum(r["copies_in_groups"] for r in X), "unresolved", sum(r["copies_unresolved_by_root"] for r in X),
              "residual groups", sum(r["residual_root_stable_groups"] for r in X), "copies in residual", sum(r["copies_in_residual_groups"] for r in X))


if __name__ == "__main__":
    main()
