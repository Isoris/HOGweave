"""Lane L90 Part 2: headline numbers of a check family, READ from the tables of the check run (nothing recomputed):
B4 run info (groups, residual groups, copies by state), hogweave pilot summary (T = M + U + D + R, clusters), acceptance by kind.
usage: python -B -X utf8 l90_part2_headline.py MYG [CYS ...]   -> RESULTS\\PART2_headline_<FAM>_2026-12-02.tsv + a copy of the small summary tables."""
import sys, os, json, glob, shutil
import pandas as pd
M = r"D:\_WL_GFC_SD_closure_2026-11-29_data\L90_2026-12-02\MIRROR_gfc073"
RES = r"F:\data\_WL_GFC_SD_closure_2026-11-29\L90_locus_maps_and_hogweave_more_families\RESULTS"
LABEL = "check run, gfcgraph 0.7.3 lane copy (configuration of record), new family, definition proposed, not of record"


def flat(d, pre=""):
    out = {}
    for k, v in d.items():
        if isinstance(v, dict):
            out.update(flat(v, pre + str(k) + "."))
        elif not isinstance(v, list):
            out[pre + str(k)] = v
    return out


for fam in sys.argv[1:]:
    rows = []
    def add(source, key, value):
        rows.append(dict(family=fam, source=source, quantity=key, value=value, label=LABEL))
    for scope, lab in (("17 taxa, T1", f"L90_CHECK_{fam}_T1_17taxa_gfc073_2026-12-02"), ("13 taxa, T1", f"L90_CHECK_{fam}_13taxa_gfc073_2026-12-02")):
        d = os.path.join(M, "L08_copy_catalogue_hog_graph", "RESULTS", f"rebuilt_trees_{fam}_L90check_2026-12-02", lab); f = os.path.join(d, f"B4_run_info_{fam}.json")
        if not os.path.exists(f):
            add("B4 run info, " + scope, "state", "not run"); continue
        j = json.load(open(f, encoding="utf-8"))
        for k in ("gfcgraph_version", "subsets_with_a_tree", "residual_scope", "root_set", "end_to_end_rows", "groups_one_gar_one_mac_not_residual"):
            add("B4 run info, " + scope, k, j.get(k, ""))
        for blk in ("primary_level_totals", "copies_by_assignment_state", "residual_by_scope", "copies_not_in_tree_by_reason_code", "end_to_end_by_tree_state", "microsynteny_vs_group"):
            for k, v in flat(j.get(blk, {})).items():
                add("B4 run info, " + scope, blk + "." + k, v)
        for t in j.get("trees", []):
            if t.get("tree_file"):
                add("B4 run info, " + scope, "tree " + t["subset_id"], f"leaves {t.get('leaves_in_tree')}; groups {t.get('groups_root_stable')} (residual {t.get('groups_residual')}); copies in groups {t.get('copies_in_groups')} (in residual groups {t.get('copies_in_residual_groups')}); unresolved by root {t.get('copies_unresolved_by_root')}; roots run {t.get('roots_run')}; scheme {t.get('scheme')}")
        for tb in sorted(glob.glob(os.path.join(d, "B4_*.tsv"))):
            add("B4 tables, " + scope, "rows of " + os.path.basename(tb), sum(1 for l in open(tb, encoding="utf-8") if not l.startswith("#")) - 1)
    hw = glob.glob(os.path.join(M, "data", "L35_hogweave_out", f"CHECK_L90_CHECK_{fam}_T1_17taxa_gfc073_2026-12-02", fam, f"pilot_summary_{fam}_*.json"))
    if hw:
        j = json.load(open(hw[0], encoding="utf-8"))
        for k, v in flat(j).items():
            add("hogweave pilot summary (17 taxa, T1)", k, v)
        small = os.path.join(M, "L35_HOGweave_cluster_matrices_network", "RESULTS", f"CHECK_L90_CHECK_{fam}_T1_17taxa_gfc073_2026-12-02"); dst = os.path.join(RES, f"PART2_{fam}_hogweave_summary_tables_CHECK_2026-12-02")
        if os.path.isdir(small):
            shutil.copytree(small, dst, dirs_exist_ok=True)
        add("hogweave", "full tables", os.path.dirname(hw[0])); add("hogweave", "summary tables copied to", dst)
    else:
        add("hogweave", "state", "not run")
    out = os.path.join(RES, f"PART2_headline_{fam}_2026-12-02.tsv")
    with open(out, "w", encoding="utf-8", newline="") as fh:
        fh.write(f"# Lane L90, 2 Dec 2026. Headline numbers of family {fam}, read from the tables of the run. LABEL: {LABEL}. Not verified by an independent verifier; the family definition is a proposal of this lane.\n")
        pd.DataFrame(rows).to_csv(fh, sep="\t", index=False)
    print(out, len(rows))
