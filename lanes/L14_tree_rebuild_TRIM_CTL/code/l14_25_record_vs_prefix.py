"""L14 step 3 check (2026-11-30): assignments of the B4 run of record (fixed L08 code, all trees) against the per-subset runs made before the fix
(labels L14_diag_<subset>, same tree files, old code). For every subset present in both: copies, group partition (pairs together), group
stability and state per copy; lists every copy whose group membership, state or stability differs.
Output: ../RESULTS/B4_RECORD_vs_PREFIX_2026-11-30.tsv (one row per subset) and B4_RECORD_vs_PREFIX_changed_copies_2026-11-30.tsv
usage: python l14_25_record_vs_prefix.py RECORD_LABEL"""
import os, sys, glob, itertools
import pandas as pd
HERE = os.path.dirname(os.path.abspath(__file__)); RES = os.path.join(HERE, "..", "RESULTS")
B4 = r"F:\data\_WL_GFC_SD_closure_2026-11-29\L08_copy_catalogue_hog_graph\RESULTS\rebuilt_trees_TRIM_CTL_2026-11-29"
REC = sys.argv[1]
def rd(p):
    try:
        return pd.read_csv(p, sep="\t", comment="#", dtype=str, keep_default_na=False) if os.path.exists(p) and os.path.getsize(p) > 0 else pd.DataFrame()
    except pd.errors.EmptyDataError:
        return pd.DataFrame()
rows = []; ch = []
for d in sorted(glob.glob(os.path.join(B4, "L14_diag_*_S*"))):
    sid = os.path.basename(d).replace("L14_diag_", ""); fam = sid.split("_")[0]
    old = rd(os.path.join(d, f"B4_copies_{fam}.tsv")); new = rd(os.path.join(B4, REC, f"B4_copies_{fam}.tsv"))
    old = old[old.subset_id == sid] if not old.empty else old; new = new[new.subset_id == sid] if not new.empty else new
    if old.empty:
        rows.append(dict(subset_id=sid, comparison="no pre-fix result (the pre-fix run stopped on this subset)", copies_record=len(new))); continue
    o = {r.copy_id: r for r in old.itertuples()}; n = {r.copy_id: r for r in new.itertuples()}; shared = sorted(set(o) & set(n))
    diff_pairs = 0
    for a, b in itertools.combinations(shared, 2):
        if (o[a].group == o[b].group and o[a].group) != (n[a].group == n[b].group and n[a].group):
            diff_pairs += 1
    changed = [c for c in shared if (o[c].state, o[c].group_stability) != (n[c].state, n[c].group_stability)]
    for c in changed:
        ch.append(dict(subset_id=sid, copy_id=c, state_prefix=o[c].state, state_record=n[c].state, stability_prefix=o[c].group_stability, stability_record=n[c].group_stability,
                       level_prefix=o[c].level, level_record=n[c].level))
    rows.append(dict(subset_id=sid, comparison="record vs pre-fix", copies_prefix=len(o), copies_record=len(n), shared=len(shared), only_prefix=len(set(o) - set(n)),
                     only_record=len(set(n) - set(o)), pairs_grouping_differs=diff_pairs, copies_state_or_stability_differs=len(changed)))
pd.DataFrame(rows).to_csv(os.path.join(RES, "B4_RECORD_vs_PREFIX_2026-11-30.tsv"), sep="\t", index=False)
pd.DataFrame(ch).to_csv(os.path.join(RES, "B4_RECORD_vs_PREFIX_changed_copies_2026-11-30.tsv"), sep="\t", index=False)
print(pd.DataFrame(rows).to_string())
