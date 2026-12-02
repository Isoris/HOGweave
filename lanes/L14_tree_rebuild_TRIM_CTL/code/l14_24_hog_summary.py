"""L14 step 2 summary (2026-11-30): per-family HOG results from the L08 B4 runs on the L14 subset trees (tables only; method-validation counts on an
unfrozen catalogue, not family counts). Reads the B4 output folders (L08 RESULTS\\rebuilt_trees_TRIM_CTL_2026-11-29\\<label>\\):
  MAIN  = 17-taxon T1 trees (scheme of record, roots, consensus, pruned 13-taxon panel, repertoire)
  T2    = 17-taxon T2 trees (alternative alignment) of TRIM_S01 / CTL_S01
  S13   = separately built 13-taxon T1 trees
Writes ../RESULTS/HOG_RESULTS_<FAM>_2026-11-30.tsv (per subset), HOG_SUMMARY_2026-11-30.json (per family numbers), HOG_COMPARISONS_2026-11-30.tsv
(T1 vs T2, 17 vs 13 separate trees, schemes), HOG_DISAGREEMENT_BY_CAUSE_2026-11-30.tsv, NOT_TREE_ELIGIBLE_COPIES_2026-11-30.tsv,
EARLIER_GROUP_COUNTS_EXPLAINED_2026-11-30.tsv.
usage: python l14_24_hog_summary.py MAIN_LABEL [T2_LABEL] [S13_LABEL] [--force]
PATCH 2026-12-01 (L08 fix round, verifier F3 / F4 / F6, decision H7; backup beside this file: *.bak_before_L08_fixround_2026-12-01).
(1) The folders compared must have been written by the SAME gfcgraph version, root set and residual scope (B4_run_info_<FAM>.json; a run
before 0.7.0 has no version key and counts as "before 0.7.0"): otherwise the script stops, unless --force is given (then the mix is printed
and written into the summary). (2) Groups and copies of RESIDUAL groups (column group_kind, gfcgraph >= 0.7.0) are counted apart from the
other assigned groups (keys *_not_residual / *_residual); the earlier keys copies_assigned / groups_assigned are kept and INCLUDE the
residual groups. No comparison logic changed."""
import os, sys, csv, json, itertools, collections
import pandas as pd
HERE = os.path.dirname(os.path.abspath(__file__)); RES = os.path.join(HERE, "..", "RESULTS")
L08 = r"F:\data\_WL_GFC_SD_closure_2026-11-29\L08_copy_catalogue_hog_graph\RESULTS"
B4 = os.path.join(L08, "rebuilt_trees_TRIM_CTL_2026-11-29"); SUB = os.path.join(L08, "tree_inputs_TRIM_CTL_2026-11-29", "subsets")
FORCE = "--force" in sys.argv; labels = [x for x in sys.argv[1:] if x != "--force"] + [None] * 3; MAIN, T2L, S13L = labels[:3]


def run_key(label):
    """(gfcgraph version, root set, residual scope) of a run folder, per family file found"""
    out = set()
    for fam in ("TRIM", "CTL"):
        p = os.path.join(B4, label, f"B4_run_info_{fam}.json")
        if os.path.exists(p):
            d = json.load(open(p, encoding="utf-8")); out.add((d.get("gfcgraph_version") or "before 0.7.0", d.get("root_set") or "full root set (before 0.7.0)", d.get("residual_scope") or "no residual kind stored"))
    return sorted(out)


RUN_KEYS = {lab: run_key(lab) for lab in (MAIN, T2L, S13L) if lab}
if len({tuple(v) for v in RUN_KEYS.values()}) > 1 or any(len(v) > 1 for v in RUN_KEYS.values()):
    msg = "B4 folders written by different gfcgraph versions / root sets / residual scopes: " + "; ".join(f"{k}: {v}" for k, v in RUN_KEYS.items())
    if not FORCE:
        sys.exit("REFUSED (l14_24): " + msg + ". Groups of such folders are not comparable (the stored scheme changed with 0.7.0). Rerun the folders with one version, or add --force to compare anyway.")
    print("WARNING (l14_24, --force): " + msg, flush=True)


def rt(p):
    try:
        return pd.read_csv(p, sep="\t", comment="#", dtype=str, keep_default_na=False) if os.path.exists(p) and os.path.getsize(p) > 0 else pd.DataFrame()
    except pd.errors.EmptyDataError:
        return pd.DataFrame()


def partition(cp, sids=None):
    """copy -> group for assigned copies (level of the scheme of record), optionally restricted to subsets"""
    if cp.empty:
        return {}
    x = cp[(cp.state == "assigned") & (cp.group != "")]
    if sids is not None:
        x = x[x.subset_id.isin(sids)]
    return {(r.subset_id, r.copy_id): r.group for r in x.itertuples()}


def compare(a, b):
    """pairs-together comparison on shared copies of two partitions (keys (subset, copy)); groups compared within subset"""
    shared = sorted(set(a) & set(b)); out = dict(shared_copies=len(shared))
    pa = pb = both = 0; changed = set()
    for s, grp in itertools.groupby(shared, key=lambda k: k[0]):
        ks = list(grp)
        for i, j in itertools.combinations(ks, 2):
            ta = a[i] == a[j]; tb = b[i] == b[j]; pa += ta; pb += tb; both += ta and tb
            if ta != tb:
                changed.update([i, j])
    out.update(pairs_together_a=pa, pairs_together_b=pb, pairs_together_both=both, copies_whose_co_members_change=len(changed))
    return out, changed


summary = {}; comp_rows = []; cause_rows = []; elig_rows = []
for fam in ("TRIM", "CTL"):
    d = os.path.join(B4, MAIN)
    trees = rt(os.path.join(d, f"B4_trees_{fam}.tsv")); cp = rt(os.path.join(d, f"B4_copies_{fam}.tsv")); sg = rt(os.path.join(d, f"B4_stability_groups_{fam}.tsv"))
    sc = rt(os.path.join(d, f"B4_scheme_comparison_at_nodes_{fam}.tsv")); ee = rt(os.path.join(d, f"B4_end_to_end_{fam}.tsv"))
    if not trees.empty:
        trees.to_csv(os.path.join(RES, f"HOG_RESULTS_{fam}_2026-11-30.tsv"), sep="\t", index=False)
    num = lambda c: pd.to_numeric(trees.get(c, pd.Series(dtype=str)), errors="coerce").fillna(0).astype(int).sum()
    ok = trees[trees.state.str.startswith("scheme stored")] if not trees.empty else trees
    S = dict(subset_trees_processed=len(ok), subset_rows=len(trees), states=dict(collections.Counter(trees.state)) if not trees.empty else {},
             groups_root_stable_primary=num("groups_root_stable"), copies_in_groups=num("copies_in_groups"), copies_unresolved_by_root=num("copies_unresolved_by_root"),
             member_sets_stable=num("member_sets_stable"), member_sets_conditional=num("member_sets_conditional"), member_sets_unstable=num("member_sets_unstable"),
             roots_run=num("roots_run"))
    if not cp.empty:
        a = cp[cp.state == "assigned"]
        S["copies_assigned"] = len(a); S["copies_by_level"] = dict(collections.Counter(a.level)); S["groups_assigned"] = a.groupby(["subset_id", "group"]).ngroups
        S["copies_by_group_stability"] = dict(collections.Counter(a.group_stability)); S["copy_states"] = dict(collections.Counter(cp.state))
        S["groups_with_N0_parent"] = int((a.group_N0 != "").sum())
        if "group_kind" in cp.columns:           # 2026-12-01: residual groups (may hold more than one ancestral gene) counted apart; the two keys above include them
            r_ = a[a.group_kind == "residual"]; n_ = a[a.group_kind != "residual"]
            S["copies_assigned_not_residual"] = len(n_); S["groups_assigned_not_residual"] = n_.groupby(["subset_id", "group"]).ngroups
            S["copies_assigned_residual"] = len(r_); S["groups_assigned_residual"] = r_.groupby(["subset_id", "group"]).ngroups
            g2 = n_.assign(hap=n_.copy_id.str.split(":").str[0]).groupby(["subset_id", "group"]).hap.apply(lambda h: sorted(h) == ["Gar", "Mac"])
            S["groups_one_Gar_one_Mac_not_residual"] = int(g2.sum())
            S["note_one_Gar_one_Mac_groups"] = "one group in the gene tree, not proof of one ancestral gene: reciprocal loss of two older paralogues gives the same tree (L08 planted cell LIMIT-1)"
        else:
            S["residual_split"] = "not available: this run folder has no column group_kind (gfcgraph before 0.7.0); copies_assigned / groups_assigned may include residual groups"
    if not sg.empty:
        f = lambda c: pd.to_numeric(sg[c], errors="coerce")
        S["member_sets_seen"] = len(sg); S["member_sets_by_state"] = dict(collections.Counter(sg.state))
        for dim in ("root_score", "topology_score", "panel_score", "repertoire_score"):
            cause_rows.append(dict(family=fam, cause=dim.replace("_score", "") + " (B4 stability dimension, member sets with score < 1 of those seen)",
                                   member_sets_affected=int((f(dim) < 1).sum()), member_sets_seen=len(sg), source=f"{MAIN}\\B4_stability_groups_{fam}.tsv"))
    if not sc.empty:
        for r in sc.itertuples():
            comp_rows.append(dict(family=fam, comparison=f"{r.level} vs {r.scheme_b}", subset_id=r.subset_id, node_equivalence=r.node_equivalence, shared_copies=r.shared_copies,
                                  groups_a=r.groups_a, groups_b=r.groups_b, pairs_together_a=r.pairs_together_a, pairs_together_b=r.pairs_together_b,
                                  pairs_together_both=r.pairs_together_both, groups_identical=r.groups_identical, groups_incompatible=r.groups_incompatible))
        g = sc.copy()
        for c in ("shared_copies", "pairs_together_a", "pairs_together_b", "pairs_together_both", "groups_identical", "groups_incompatible", "groups_a", "groups_b"):
            g[c] = pd.to_numeric(g[c], errors="coerce").fillna(0)
        S["scheme_comparison_totals"] = {k: v[["shared_copies", "groups_a", "groups_b", "pairs_together_a", "pairs_together_b", "pairs_together_both", "groups_identical", "groups_incompatible"]].sum().astype(int).to_dict()
                                         for k, v in g.groupby(g.level + " vs " + g.scheme_b)}
    base = partition(cp)
    for lab, name in ((T2L, "T1 vs T2 (17 taxa; alternative alignment, FAMSA UPGMA guide tree)"), (S13L, "17-taxon T1 vs separately built 13-taxon T1")):
        if not lab:
            continue
        cp2 = rt(os.path.join(B4, lab, f"B4_copies_{fam}.tsv")); other = partition(cp2)
        sids = sorted({k[0] for k in other})
        for sid in sids:
            a = {k: v for k, v in base.items() if k[0] == sid}; b = {k: v for k, v in other.items() if k[0] == sid}
            if not a or not b:
                continue
            res, ch = compare(a, b)
            comp_rows.append(dict(family=fam, comparison=name, subset_id=sid, **res, changed_copies=";".join(sorted(c for _, c in ch))[:4000]))
            cause_rows.append(dict(family=fam, cause=name, subset_id=sid, copies_affected=res["copies_whose_co_members_change"], shared_copies=res["shared_copies"],
                                   source=f"{lab}\\B4_copies_{fam}.tsv vs {MAIN}"))
    if not ee.empty:
        ne = ee[ee.tree_state != "leaf of a subset tree"]
        nit = rt(os.path.join(SUB, f"{fam}_not_in_any_tree.tsv")); why = {}
        for r in nit.itertuples():
            if r.copy_id:
                why.setdefault(r.copy_id, set()).add(r.reasons)
        for r in ne.itertuples():
            elig_rows.append(dict(family=fam, copy_id=r.copy_id, hap=r.hap, membership_state=r.membership_state, tree_state=r.tree_state, subset_id=r.subset_id,
                                  reason_not_in_tree=" | ".join(sorted(why.get(r.copy_id, []))) or ("membership " + r.membership_state + ": " + r.membership_reason if r.membership_state == "rejected" else "not stated in the L08 tables"),
                                  flags=r.flags, excluded_interval=r.excluded_interval))
        S["end_to_end_copies"] = len(ee); S["end_to_end_by_tree_state"] = dict(collections.Counter(ee.tree_state))
    summary[fam] = S
json.dump(dict(labels=dict(main=MAIN, t2=T2L, s13=S13L), b4_runs={k: [list(x) for x in v] for k, v in RUN_KEYS.items()}, forced_mixed_versions=bool(FORCE and len({tuple(v) for v in RUN_KEYS.values()}) > 1), families=summary), open(os.path.join(RES, "HOG_SUMMARY_2026-11-30.json"), "w"), indent=1, default=str)
pd.DataFrame(comp_rows).to_csv(os.path.join(RES, "HOG_COMPARISONS_2026-11-30.tsv"), sep="\t", index=False)
pd.DataFrame(cause_rows).to_csv(os.path.join(RES, "HOG_DISAGREEMENT_BY_CAUSE_2026-11-30.tsv"), sep="\t", index=False)
pd.DataFrame(elig_rows).to_csv(os.path.join(RES, "NOT_TREE_ELIGIBLE_COPIES_2026-11-30.tsv"), sep="\t", index=False)
# earlier group counts (spec 06 / W33) recomputed from hog_n8_ml_sh80_c0.5_genes.tsv (script 25, build-1 trees)
h = pd.read_csv(r"F:\data\manuscript_ready\_repetitive\analysis_array_catalogue_lifton\out\hog_n8_ml_sh80_c0.5_genes.tsv", sep="\t", dtype=str)
er = []
for fam, s in (("TRIM", "ubiquitin_protein_ligase_trim16_like"), ("TRIM", "tripartite_motif_containing_16_like"), ("TRIM", "ubiquitin_isg15_ligase"), ("CTL", "c_type_lectin_domain"), ("CTL", "cd209_antigen_like")):
    m = pd.read_csv(rf"F:\data\gene_trees_loci_2026-10-30\families\{s}\members.tsv", sep="\t", dtype=str); key = set(zip(m.hap, m.gid))
    x = h[h.slug == s]; xm = x[[(a, b) in key for a, b in zip(x.hap, x.gid)]]
    eq = lambda y: sum(1 for _, v in y.groupby("hog") if (v.hap == "Gar").sum() == (v.hap == "Mac").sum())
    er.append(dict(family=fam, label_tree=s, universe="all Gar / Mac leaves of the build-1 tree", copies=len(x), groups=x.hog.nunique(), groups_Gar_eq_Mac=eq(x)))
    er.append(dict(family=fam, label_tree=s, universe="array members only (members.tsv of the label)", copies=len(xm), groups=xm.hog.nunique(), groups_Gar_eq_Mac=eq(xm)))
pd.DataFrame(er).to_csv(os.path.join(RES, "EARLIER_GROUP_COUNTS_EXPLAINED_2026-11-30.tsv"), sep="\t", index=False)
print(json.dumps(summary, indent=1, default=str)[:6000])
