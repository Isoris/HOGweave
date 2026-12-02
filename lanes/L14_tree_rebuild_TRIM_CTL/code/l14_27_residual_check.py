"""L14 (2026-11-30): residual groups in the B4 check run, per family, subset and level (N12 = Gar-Mac ancestor, N0 = deepest level), read from the
L08 reconciliation output exactly as L28 did (code\\l28_b4_residual_check.py of L28, reused read-only through its l28_lib): a root-stable group
(B4 core over the rooted readings of the B4 root set) counts as residual when Rooted.hogs gives it kind 'residual' (an unresolved duplication at or
above the level inside: it may hold more than one ancestral gene) in at least one rooted reading. B4 stores such groups as ordinary groups.
Nothing in L08 / L28 is edited. Output: ../RESULTS/B4_CHECK_residual_groups_2026-11-30.tsv (+ copy list for the figures)
usage: python l14_27_residual_check.py [TREES_DIR] [B4_RUN_FOLDER or label]
PATCH 2026-12-01 (L08 fix round, verifier F4, coordinator decision H7; backup beside this file: *.bak_before_L08_fixround_2026-12-01).
A B4 run made with gfcgraph >= 0.7.0 STORES the kind of every group (column group_kind). When the second argument names such a run
folder, this script reads the residual groups from the stored tables (B4_group_provenance_<FAM>.tsv, B4_trees_<FAM>.tsv) and writes
B4_STORED_residual_groups_<label>.tsv / B4_STORED_residual_copies_<label>.tsv; nothing is recomputed. Without that argument, or for an
older run folder, the earlier behaviour runs unchanged (recount with b4.DEFAULT_ROOTS = the FULL root set) with a printed warning: that
recount does not describe a 0.7.x run, whose stored scheme uses the loss-aware roots. The analysis logic below is unchanged."""
import os, sys, time
sys.dont_write_bytecode = True
L28 = r"F:\data\_WL_GFC_SD_closure_2026-11-29\L28_duplication_age_bracketed\code"; sys.path.insert(0, L28)
import l28_lib as L
from gfcgraph import b4 as B4
HERE = os.path.dirname(os.path.abspath(__file__)); RES = os.path.join(HERE, "..", "RESULTS")
TD = sys.argv[1] if len(sys.argv) > 1 else r"D:\_WL_tree_rebuild_TRIM_CTL_2026-11-29\b4_trees"
GM = ("Clarias_gariepinus", "Clarias_macrocephalus")


def _stored(run):
    """residual groups of a gfcgraph >= 0.7.0 run, read from its stored tables -> True when done"""
    import json
    run = run if os.path.isdir(run) else os.path.join(L.B4ROOT, run); label = os.path.basename(os.path.normpath(run)); rows = []; copies = []; ver = set()
    for fam in ("TRIM", "CTL"):
        ip = os.path.join(run, f"B4_run_info_{fam}.json"); pp = os.path.join(run, f"B4_group_provenance_{fam}.tsv")
        v = json.load(open(ip, encoding="utf-8")).get("gfcgraph_version") if os.path.exists(ip) else None
        if not v or not os.path.exists(pp):
            return False
        pv = L.read_tsv(pp)
        if pv and "group_kind" not in pv[0]:
            return False
        ver.add(v); unres = {r["subset_id"]: r.get("copies_unresolved_by_root", "") for r in L.read_tsv(os.path.join(run, f"B4_trees_{fam}.tsv"))}; prim = {}
        for r in pv:
            if r["level_is_primary"] == "yes":
                prim[r["subset_id"]] = r["level"]
        for key in sorted({(r["subset_id"], r["level"]) for r in pv}):
            X = [r for r in pv if (r["subset_id"], r["level"]) == key]; R_ = [r for r in X if r["group_kind"] == "residual"]
            rows.append(dict(family=fam, subset_id=key[0], level=key[1], state="read from the stored tables", readings=X[0]["n_roots_run"], root_stable_groups=len(X), copies_in_groups=sum(int(r["n_copies"]) for r in X),
                             copies_unresolved_by_root=unres.get(key[0], "") if prim.get(key[0]) == key[1] else "", residual_root_stable_groups=len(R_), copies_in_residual_groups=sum(int(r["n_copies"]) for r in R_)))
            for r in R_:
                for c in r["copies"].split(";"):
                    copies.append(dict(family=fam, subset_id=key[0], level=key[1], copy_id=c, leaf="", residual_group_size=r["n_copies"], group=r["group"], group_flags=r["group_flags"]))
    head = f"Residual groups of the B4 run {label} as STORED by gfcgraph {'/'.join(sorted(ver))} (column group_kind of B4_group_provenance; nothing recomputed). Stored scheme = loss-aware roots; a residual group may hold more than one ancestral gene."
    L.write_tsv(os.path.join(RES, f"B4_STORED_residual_groups_{label}.tsv"), rows, head); L.write_tsv(os.path.join(RES, f"B4_STORED_residual_copies_{label}.tsv"), copies, head)
    for fam in ("TRIM", "CTL"):
        for level in ("N12", "N0"):
            X = [r for r in rows if r["family"] == fam and r["level"] == level]
            print(fam, level, "subsets", len(X), "groups", sum(r["root_stable_groups"] for r in X), "copies", sum(r["copies_in_groups"] for r in X), "residual groups", sum(r["residual_root_stable_groups"] for r in X),
                  "copies in residual", sum(r["copies_in_residual_groups"] for r in X), "(stored tables of", label + ")")
    return True


if len(sys.argv) > 2 and _stored(sys.argv[2]):
    sys.exit(0)
print("WARNING (l14_27): recounting residual groups with b4.DEFAULT_ROOTS = the FULL root set (the stored scheme of runs before gfcgraph 0.7.0). "
      "This does NOT describe a run made with gfcgraph >= 0.7.0 (loss-aware roots, group_kind stored): for such a run give the run folder as the second argument.", flush=True)
st_full = L.species_tree(); rows = []; copies = []; t0 = time.time()
for fam in ("TRIM", "CTL"):
    lm = L.read_tsv(os.path.join(L.SUB, f"{fam}_subset_leaf_map.tsv")); cid = {(r["subset_id"], r["leaf_id"]): r["copy_id"] for r in lm}
    subs = [r["subset_id"] for r in L.read_tsv(os.path.join(L.SUB, f"{fam}_subsets.tsv")) if r["tree_state"] == "tree_input"]
    for sid in subs:
        f = os.path.join(TD, sid + "_17taxa_T1.treefile")
        if not os.path.exists(f):
            continue
        lab = {r["leaf_id"]: f"{r['species']}|{r['leaf_id']}|{sid}" for r in lm if r["subset_id"] == sid}
        gt = L.R.gene_tree_from_newick(L.relabel(open(f, encoding="utf-8").read(), lab)); taxa = set(gt.leaf.values())
        st, _, _ = L.R.prune_species_tree(st_full, taxa)
        specs = list(B4.DEFAULT_ROOTS) + ([{"outgroup": [L.OUTGROUP]}] if L.OUTGROUP in taxa else [])
        for level in ("N12", "N0"):
            lv = L.R.resolve_level(st_full, level, st, taxa)
            if lv["state"] == L.R.NOT_ASSESSABLE:
                rows.append(dict(family=fam, subset_id=sid, level=level, state="NOT_ASSESSABLE")); continue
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
                    parts.append(L.R.partition_of(rd, lv["node"], lambda i: gt.label[i] if gt.leaf[i] in GM else None))
                    for g in rd.hogs(lv["node"]):
                        if g["kind"] == "residual":
                            resid |= {frozenset(gt.label[i] for i in g["leaves"] if gt.leaf[i] in GM)}
            core, unres = B4._core(parts); rcore = [g for g in core if frozenset(g) in resid]
            rows.append(dict(family=fam, subset_id=sid, level=level, state="assessed", readings=len(parts), root_stable_groups=len(core), copies_in_groups=sum(len(g) for g in core),
                             copies_unresolved_by_root=len(unres), residual_root_stable_groups=len(rcore), copies_in_residual_groups=sum(len(g) for g in rcore)))
            for g in rcore:
                for leaf in g:
                    copies.append(dict(family=fam, subset_id=sid, level=level, copy_id=cid.get((sid, leaf.split("|")[1]), ""), leaf=leaf.split("|")[1], residual_group_size=len(g)))
    print(fam, round(time.time() - t0, 1), flush=True)
L.write_tsv(os.path.join(RES, "B4_CHECK_residual_groups_2026-11-30.tsv"), rows,
            "CHECK RUN, NOT THE RUN OF RECORD (L08 residual-flag fix pending). Root-stable groups (B4 root set) that are 'residual' in Rooted.hogs in at least one rooted reading: may hold more than one ancestral gene; B4 stores them as ordinary groups. Method of L28 l28_b4_residual_check.py, levels N12 and N0.")
L.write_tsv(os.path.join(RES, "B4_CHECK_residual_copies_2026-11-30.tsv"), copies, "Copies in residual root-stable groups (for the figure marks). CHECK RUN.")
for fam in ("TRIM", "CTL"):
    for level in ("N12", "N0"):
        X = [r for r in rows if r["family"] == fam and r["level"] == level and r["state"] == "assessed"]
        print(fam, level, "subsets", len(X), "groups", sum(r["root_stable_groups"] for r in X), "copies", sum(r["copies_in_groups"] for r in X),
              "unresolved", sum(r["copies_unresolved_by_root"] for r in X), "residual groups", sum(r["residual_root_stable_groups"] for r in X), "copies in residual", sum(r["copies_in_residual_groups"] for r in X))
