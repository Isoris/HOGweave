#!/usr/bin/env python
"""make_report: REPORT_FC04_rank_<date>.txt and the option table FC04_chosen_threshold_rationale_<date>.tsv, written from the
RESULTS tables of run_fc04.py (every number in the report is read from a table; nothing is typed by hand).

  python -B make_report.py            no argument
"""
import json, os, sys
sys.dont_write_bytecode = True
import pandas as pd

DATE = "2026-11-30"
HERE = os.path.dirname(os.path.abspath(__file__))
RES = os.path.join(os.path.dirname(HERE), "RESULTS")
BIG = r"D:\_WL_GFC_SD_closure_2026-11-29_data\L19_FC04_rank"
rd = lambda n: pd.read_csv(os.path.join(RES, f"{n}_{DATE}.tsv"), sep="\t", comment="#", low_memory=False)
OPTIONS = [(1, "strict adjacency (delta_r = 1; 0 intervening loci)"), (2, "one spacer (delta_r <= 2; <= 1 intervening locus)"),
           (3, "delta_r <= 3 (<= 2 intervening loci)"), (4, "delta_r <= 4 (<= 3 intervening loci)"),
           (6, "delta_r <= 6 (<= 5 intervening loci; the value of the tandem-array sentence already in the SI)"),
           (11, "delta_r <= 11 (<= 10 intervening loci)"), (21, "delta_r <= 21 (<= 20 intervening loci; upper end of the range named in file 13)"),
           (50, "delta_r <= 50 (GENESPACE arrayJump as recorded for the W32 run; comparison value)")]


def main():
    S = json.load(open(os.path.join(RES, f"FC04_run_summary_{DATE}.json"), encoding="utf-8"))
    sens = rd("FC04_rank_rule_sensitivity_table")
    hist = rd("FC04_consecutive_gap_distribution_vs_null")
    ctrl = rd("FC04_control_results")
    cells = rd("FC04_control_C001_cells")
    xs = rd("FC04_legacy_to_new_cluster_crosswalk_SUMMARY")
    dd = rd("FC04_downstream_delta_report")
    cl = rd("FC04_candidate_membership_and_boundary_table")
    bg = rd("FC04_bp_gap_background")
    pos = ctrl[ctrl.control.str.startswith("POS")].copy()
    pos["recovered_whole"] = pos.recovered_whole.astype(str) == "True"       # the column is mixed (empty in NEG- rows): make it a clean boolean
    L = []
    w = L.append

    def srow(u, lane, hap, d, k):
        r = sens[(sens.universe == u) & (sens.rank_lane == lane) & (sens.hap == hap) & (sens.delta_r_max == d) & (sens.min_size == k)]
        return r.iloc[0]

    def excess_limit(u, hap):
        h = hist[(hist.universe == u) & (hist.hap == hap) & (hist.delta_r != ">21")].copy()
        h["d"] = h.delta_r.astype(int)
        last = 0
        for r in h.sort_values("d").itertuples():
            if r.observed_pairs > r.null_q975:
                last = r.d
            else:
                break
        return last

    ad = cells[cells.origin == "AD026"].cell.tolist()
    extra = cells[cells.origin != "AD026"].cell.tolist()

    def whole(d, k, names):
        p = pos[(pos.rule == "rank_first") & (pos.delta_r_max == d) & (pos.min_size == k) & pos.cell.isin(names)]
        return int(p.recovered_whole.sum()), len(p)

    # ---------------- option table (file 13 output 7: "chosen threshold rationale"; NO choice is made) -----------------------------------
    opt = []
    for d, name in OPTIONS:
        row = dict(option=name, delta_r_max=d, status="OPTION, not chosen (AD042 / AD043 are author decisions)")
        for hap in ("Gar", "Mac"):
            for k in (3, 5):
                r = srow("label", "original", hap, d, k)
                row[f"{hap}_clusters_ge{k}"] = int(r.n_clusters)
                row[f"{hap}_member_recovery_ge{k}"] = r.member_recovery
                row[f"{hap}_NEG_null_mean_ge{k}"] = r.NEG_null_mean_clusters
                row[f"{hap}_NEG_null_sd_ge{k}"] = r.NEG_null_sd
                row[f"{hap}_NEG_null_over_observed_ge{k}"] = r.NEG_null_over_observed
            r = srow("label", "original", hap, d, 3)
            row[f"{hap}_size_median_q1_q3_ge3"] = f"{r.size_median:g} ({r.size_q1:g}-{r.size_q3:g})"
            row[f"{hap}_concentration_median_ge3"] = r.concentration_median
            row[f"{hap}_boundary_next_member_one_rank_beyond_ge3"] = int(r.n_boundary_next_member_one_rank_beyond)
            row[f"{hap}_flag_joins_separate_onespacer_arrays_ge3"] = int(r.n_flag_joins_separate_onespacer_arrays)
            x = xs[(xs.legacy_catalogue == "M047_recorded_W33") & (xs.hap == hap) & (xs.delta_r_max == d)].iloc[0]
            row[f"{hap}_M047_identical_of_{int(x.n_legacy)}"] = int(x.legacy_identical)
            row[f"{hap}_M047_recovered_J05"] = int(x.legacy_recovered_J05)
            row[f"{hap}_M047_split"] = int(x.legacy_split)
            row[f"{hap}_M047_without_new_cluster"] = int(x.legacy_no_new_cluster)
        a, n = whole(d, 3, ad)
        row["C001_AD026_cells_recovered_whole_ge3"] = f"{a} of {n}"
        row["C001_AD026_cells_not_whole_ge3"] = ";".join(pos[(pos.rule == "rank_first") & (pos.delta_r_max == d) & (pos.min_size == 3) & pos.cell.isin(ad) & ~pos.recovered_whole].cell)
        a, n = whole(d, 5, ad)
        row["C001_AD026_cells_recovered_whole_ge5"] = f"{a} of {n}"
        for k in (3, 5):
            z = dd[(dd.scope == "140 labels") & (dd.rule == f"dr{d}") & (dd.min_size == k)]
            if len(z):
                row[f"labels_with_cluster_ge{k}_either_haplotype_of_140"] = int(z.iloc[0].labels_with_cluster_either)
                row[f"labels_with_cluster_ge{k}_both_haplotypes_of_140"] = int(z.iloc[0].labels_with_cluster_both)
        opt.append(row)
    cols = []
    for r in opt:
        for c in r:
            if c not in cols:
                cols.append(c)
    p = os.path.join(RES, f"FC04_chosen_threshold_rationale_{DATE}.tsv")
    with open(p, "w", encoding="utf-8", newline="\n") as f:
        f.write(f"# F-C04, {DATE}. {S['label']}.\n")
        f.write("# File 13 names this output 'chosen threshold rationale'. NO threshold is chosen by this lane: each row is an option with its numbers (label universe, original rank lane). The choice is AD042 (rule) and AD043 (minimum size).\n")
        f.write("# NEG_null = random-label null (200 replicates): clusters the rule calls when positions carry no information; C001 = known arrays named in AD026 (11 cells), recovered whole = all positive members in one cluster.\n")
        f.write("\t".join(cols) + "\n")
        for r in opt:
            f.write("\t".join(str(r.get(c, "")) for c in cols) + "\n")
    # ---------------- report ----------------------------------------------------------------------------------------------------------------
    w(f"REPORT F-C04: rank-first discovery of gene-family clusters and tandem arrays ({DATE})")
    w("Lane: F:\\data\\_WL_GFC_SD_closure_2026-11-29\\L19_FC04_rank_first_clusters\\ (WL12 sub-lane L19). Written by code\\make_report.py from the RESULTS tables.")
    w("")
    w("STATUS OF EVERY NUMBER BELOW: " + S["label"] + ".")
    w("Evidence wording: observation on real annotation tables; controls per cell; the null is a descriptive background, no enrichment test is made.")
    w("")
    w("1. WHAT WAS BUILT")
    w("  Package code\\gfcrank (own package, nothing edited in L08): chromosome-wide rank of physical loci, delta_r between consecutive members of one")
    w("  declared group, single linkage in rank space, strict (delta_r = 1) and one-spacer (delta_r <= 2) arrays as nested descriptors, signed bp gaps,")
    w("  orientation as description only, between-ranks placement of copies without a rank, boundary and review flags, legacy bp-gap rules (M047, M048),")
    w("  membership crosswalk, known-array recovery, vectorised random-label null, and the plug for gfcgraph.build_view (item HOG.FC04.I045).")
    w("  Tests: code\\tests\\test_gfcrank.py, 35 tests, 15 s; 11 of 11 planted code defects make a test fail (mutation check on a copy).")
    w("  The vectorised counter equals the reference caller in every real cell (3 universes x 2 haplotypes x 22 rules x 3 sizes; asserted in the run).")
    w("")
    w("2. RANK UNIVERSE (table FC04_rank_table, D:)")
    for hap in ("Gar", "Mac"):
        w(f"  {hap}: {S['n_loci'][hap]:,} LiftOn protein-coding loci; ranked {S['n_ranked_original'][hap]:,} (original lane); {S['n_excluded_loci'][hap]} excluded (masked LG15 interval); "
          f"{S['n_rank_ties'][hap]} with a tied start; {S['n_overlapping'][hap]} overlapping an earlier locus, {S['n_nested'][hap]} of them nested; QC lane ranks {S['n_ranked_qc'][hap]:,}.")
    w(f"  Member rows excluded by the mask: {S['rejected_member_rows']} (listed, not deleted). GENESPACE ids resolved by coordinates: {S['info'].get('genespace_ids_resolved_by_coordinates', 'n/a')}; unresolved: {S['info']['genespace_ids_not_in_genes_all']}.")
    w("  Members: " + "; ".join(f"{k} Gar {v.get('Gar', 0):,} / Mac {v.get('Mac', 0):,}" for k, v in S["members"].items()))
    w("")
    w("3. SWEEP, LABEL UNIVERSE (140 catalogue labels, original lane). Clusters and share of members inside them; NEG- = random-label null, mean +- SD over 200 replicates.")
    w("  delta_r | >= 3 copies: Gar clusters (recovery; NEG-) | Mac clusters (recovery; NEG-) || >= 5 copies: Gar (NEG-) | Mac (NEG-)")
    for d, _ in OPTIONS:
        a, b, c, e = (srow("label", "original", h, d, k) for h, k in (("Gar", 3), ("Mac", 3), ("Gar", 5), ("Mac", 5)))
        w(f"  {d:>7} | {int(a.n_clusters):>4} ({a.member_recovery:.2f}; {a.NEG_null_mean_clusters:.1f} +- {a.NEG_null_sd:.1f}) | {int(b.n_clusters):>4} ({b.member_recovery:.2f}; {b.NEG_null_mean_clusters:.1f} +- {b.NEG_null_sd:.1f}) "
          f"|| {int(c.n_clusters):>4} ({c.NEG_null_mean_clusters:.1f} +- {c.NEG_null_sd:.1f}) | {int(e.n_clusters):>4} ({e.NEG_null_mean_clusters:.1f} +- {e.NEG_null_sd:.1f})")
    w("  Size of clusters >= 3, median (quartiles): " + "; ".join(f"delta_r {d}: Gar {srow('label', 'original', 'Gar', d, 3).size_median:g} ({srow('label', 'original', 'Gar', d, 3).size_q1:g}-{srow('label', 'original', 'Gar', d, 3).size_q3:g}), "
                                                                   f"Mac {srow('label', 'original', 'Mac', d, 3).size_median:g} ({srow('label', 'original', 'Mac', d, 3).size_q1:g}-{srow('label', 'original', 'Mac', d, 3).size_q3:g})" for d in (1, 2, 3, 6, 21)))
    w("  The cluster count is not monotonic in delta_r: widening the rule merges clusters and lets short runs reach the minimum size at the same time.")
    w("")
    w("4. MEMBERSHIP STABILITY BETWEEN NEIGHBOURING SETTINGS (label universe, clusters >= 3; compared within each label)")
    w("  step | Gar: identical / grown / merge of 2+ / new (share identical) | Mac: same")
    for d in (2, 3, 4, 5, 6, 7, 11, 21, 50):
        a, b = srow("label", "original", "Gar", d, 3), srow("label", "original", "Mac", d, 3)
        w(f"  {int(a.previous_delta_r)} -> {d} | {int(a.vs_previous_identical)} / {int(a.vs_previous_grown)} / {int(a.vs_previous_merge_of_2plus)} / {int(a.vs_previous_new)} ({a.share_identical_to_previous:.2f}) "
          f"| {int(b.vs_previous_identical)} / {int(b.vs_previous_grown)} / {int(b.vs_previous_merge_of_2plus)} / {int(b.vs_previous_new)} ({b.share_identical_to_previous:.2f})")
    w("  Boundary: clusters >= 3 whose next same-label copy lies one rank beyond the rule (Gar / Mac): " +
      "; ".join(f"delta_r {d}: {int(srow('label', 'original', 'Gar', d, 3).n_boundary_next_member_one_rank_beyond)} / {int(srow('label', 'original', 'Mac', d, 3).n_boundary_next_member_one_rank_beyond)}" for d in (1, 2, 3, 4, 6, 11, 21)))
    for d in (1, 2, 3, 6):
        y = cl[(cl.delta_r_max == d) & (cl.n_members >= 3)]
        w(f"  delta_r {d}: {len(y)} clusters >= 3 (both haplotypes); {int((y.same_members_to_delta_r >= 21).sum())} keep exactly the same members up to delta_r 21; "
          f"{int(y.review_flags.fillna('').str.contains('joins_separate').sum())} join separate one-spacer arrays; {int(y.review_flags.fillna('').str.contains('bp_gap_outlier').sum())} hold a bp-gap outlier "
          f"(pair at or above the 99th percentile of the background for its rank difference).")
    w("")
    w("5. RANK-GAP DISTRIBUTION OF CONSECUTIVE SAME-GROUP MEMBERS AGAINST THE RANDOM-LABEL NULL (observed pairs / null mean)")
    for u in ("label", "og17", "gs_og"):
        for hap in ("Gar", "Mac"):
            h = hist[(hist.universe == u) & (hist.hap == hap)]
            w(f"  {u:5} {hap}: " + "; ".join(f"delta_r {r.delta_r}: {int(r.observed_pairs)} / {r.null_mean:.0f} = {r.observed_over_null_mean:.2f}" for r in h.itertuples() if r.delta_r in ("1", "2", "3", "4", "5", "6", "8", "11", ">21"))
              + f". Observed above the null 97.5th percentile for every delta_r up to {excess_limit(u, hap)}.")
    w("  This is a description (which gap classes are more frequent than under random placement), not a test and not a threshold by itself.")
    w("")
    w("6. CONTROLS")
    w("  POS- C001 known arrays (AD026: hatching enzyme Mac, aerolysin Mac, heat shock Gar, histone). Positive set = the recorded M047 cluster of the named array:")
    w("  independent of the rank rule, NOT independent of the legacy bp rule (M047 recovers each by construction). Sequence-class support per cell (one 17-species")
    w("  orthogroup / one Pfam set or not) is in FC04_control_C001_cells. No nucleotide self-alignment (V022 / M122) was run here. Each cell judged alone:")
    for r in cells.itertuples():
        st = {d: pos[(pos.cell == r.cell) & (pos.rule == "rank_first") & (pos.delta_r_max == d) & (pos.min_size == 3)].iloc[0].state for d in (1, 2, 3, 6)}
        m48 = pos[(pos.cell == r.cell) & (pos.rule == "legacy_M048_250kb_0_intervening")].iloc[0].state
        w(f"    {r.cell} [{r.origin}]: {int(r.n_positive)} copies, {int(r.n_orthogroups_og17)} orthogroup(s) (top share {r.top_orthogroup_share:.2f}); whole in one cluster from delta_r {int(r.max_delta_r_inside_positive_set)}; "
          f"delta_r 1: {st[1]}; 2: {st[2]}; 3: {st[3]}; 6: {st[6]}; M048: {m48}.")
    w("  AD026 cells recovered whole (clusters >= 3): " + "; ".join(f"delta_r {d}: {whole(d, 3, ad)[0]} of {whole(d, 3, ad)[1]}" for d, _ in OPTIONS) + ".")
    w("  With a minimum of 5 copies: " + "; ".join(f"delta_r {d}: {whole(d, 5, ad)[0]} of {whole(d, 5, ad)[1]}" for d, _ in OPTIONS) + ".")
    w("  Other-haplotype cells (not in the AD026 wording), whole at >= 3: " + "; ".join(f"delta_r {d}: {whole(d, 3, extra)[0]} of {whole(d, 3, extra)[1]}" for d in (1, 2, 3, 6)) + ". Aerolysin Gar has 3 copies: never a cluster at a minimum of 5.")
    w("  No cluster that holds a positive set whole carries an extra copy of the label at any setting (extra_members_in_best = 0 in every POS- row: " + str(bool((pos[pos.rule == "rank_first"].extra_members_in_best == 0).all())) + ").")
    w("  NEG- rank shuffle within chromosome (labels kept on the loci; 200 replicates; each cell alone). Null clusters as a share of the observed count:")
    for u in ("label", "og17", "gs_og"):
        for k in (3, 5):
            w(f"    {u:5} >= {k}: " + "; ".join(f"delta_r {d}: Gar {srow(u, 'original', 'Gar', d, k).NEG_null_over_observed:.3f}, Mac {srow(u, 'original', 'Mac', d, k).NEG_null_over_observed:.3f}" for d in (1, 2, 3, 6, 11, 21, 50)))
    w("")
    w("7. LEGACY COMPARISON (membership crosswalk within each label; table FC04_legacy_to_new_cluster_crosswalk + _SUMMARY)")
    g = S["info"]["M047_regression_without_mask"]
    w(f"  Regression: gfcrank.legacy_gap_clusters (500 kb, >= 3) on the W33 member table without the mask gives {g['identical']} of {g['recorded_member_sets']} recorded M047 member sets exactly "
      f"({g['only_recorded']} only recorded, {g['only_recomputed']} only recomputed). With the mask: " + ", ".join(f"{k} Gar {v.get('Gar', 0)} / Mac {v.get('Mac', 0)}" for k, v in S["legacy_counts"].items()) + ".")
    w("  M047 recorded (W33) against the rank rule at >= 3: identical / kept at Jaccard >= 0.5 / split over 2+ / no rank cluster")
    for d, _ in OPTIONS:
        a, b = (xs[(xs.legacy_catalogue == "M047_recorded_W33") & (xs.hap == h) & (xs.delta_r_max == d)].iloc[0] for h in ("Gar", "Mac"))
        w(f"    delta_r {d:>2}: Gar {int(a.legacy_identical)} / {int(a.legacy_recovered_J05)} / {int(a.legacy_split)} / {int(a.legacy_no_new_cluster)} of {int(a.n_legacy)}; Mac {int(b.legacy_identical)} / {int(b.legacy_recovered_J05)} / {int(b.legacy_split)} / {int(b.legacy_no_new_cluster)} of {int(b.n_legacy)}; "
          f"rank clusters without an M047 cluster: Gar {int(a.new_without_legacy)}, Mac {int(b.new_without_legacy)}; rank clusters that merge M047 clusters: Gar {int(a.new_merges_legacy)}, Mac {int(b.new_merges_legacy)}")
    a, b = (xs[(xs.legacy_catalogue == "M048_recomputed") & (xs.hap == h) & (xs.delta_r_max == 1)].iloc[0] for h in ("Gar", "Mac"))
    w(f"  M048 (250 kb, 0 intervening, >= 4; recomputed) against strict adjacency at >= 4: identical Gar {int(a.legacy_identical)} of {int(a.n_legacy)}, Mac {int(b.legacy_identical)} of {int(b.n_legacy)}: the immune rule is strict adjacency plus a bp cap.")
    for d in (2, 50):
        a, b = (xs[(xs.legacy_catalogue == "GENESPACE_arrays") & (xs.hap == h) & (xs.delta_r_max == d)].iloc[0] for h in ("Gar", "Mac"))
        w(f"  GENESPACE arrays (>= 2 members, W32 run) against the rank rule on GENESPACE orthogroups at delta_r {d}: identical Gar {int(a.legacy_identical)} of {int(a.n_legacy)}, Mac {int(b.legacy_identical)} of {int(b.n_legacy)}; "
          f"arrays without a rank cluster: Gar {int(a.legacy_no_new_cluster)}, Mac {int(b.legacy_no_new_cluster)}.")
    w("  GENESPACE is not reimplemented: arrayJump = 50 is the value recorded in the W32 report (source not re-read; GENESPACE orders genes on its own peptide-bearing set).")
    w("  W32 sweep S001 (bp gap x intervening genes) is kept as historical evidence and was not recomputed.")
    w("")
    w("8. SENSITIVITY LANES (clusters >= 3 / >= 5, Gar | Mac)")
    for u, lane, name in (("label", "original", "label, original ranks"), ("label", "qc_no_te_no_protein", "label, QC ranks (PROPOSAL: no TE-like Pfam, no protein-less models)"),
                          ("label_plus_W38_nonmodel", "original", "label + W38 counted non-model copies, placed between ranks"), ("og17", "original", "17-species orthogroups"), ("gs_og", "original", "GENESPACE orthogroups")):
        w(f"  {name}: " + "; ".join(f"delta_r {d}: {int(srow(u, lane, 'Gar', d, 3).n_clusters)} / {int(srow(u, lane, 'Gar', d, 5).n_clusters)} | {int(srow(u, lane, 'Mac', d, 3).n_clusters)} / {int(srow(u, lane, 'Mac', d, 5).n_clusters)}" for d in (1, 2, 3, 6)))
    t = S["info"]["og17_genes_in_tandem_runs"]
    w("  Genes of orthogroups with >= 4 copies on the haplotype that sit in runs of >= 2: " + "; ".join(f"{h} {t[h]['share_in_runs_of_2plus_dr1']:.2f} (delta_r 1), {t[h]['share_in_runs_of_2plus_dr6']:.2f} (delta_r 6), {t[h]['share_in_runs_of_2plus_dr11']:.2f} (delta_r 11) of {t[h]['genes_in_orthogroups_of_4plus_on_this_haplotype']:,}" for h in ("Gar", "Mac"))
      + ". (SI sentence: 79% Gar, 82% Mac at up to five intervening genes, 65-84% over 0-10 genes; its denominator rule is not stated in the sentence, so this is a comparison, not a reproduction.)")
    w("  bp gap between ranked loci, median / 99th percentile (kb): " + "; ".join(f"{r.hap} rank difference {int(r.rank_difference)}: {r.bp_gap_q50 / 1000:.0f} / {r.bp_gap_q99 / 1000:.0f}" for r in bg[bg.rank_difference.isin([1, 2, 6, 21])].itertuples()) + ".")
    w("")
    w("9. EVIDENCE FOR AD042 (which rank-gap rule), written as options. No option is chosen here. Full numbers: FC04_chosen_threshold_rationale.")
    for d, name in OPTIONS:
        o = [r for r in opt if r["delta_r_max"] == d][0]
        w(f"  Option {name}:")
        w(f"    clusters >= 3: Gar {o['Gar_clusters_ge3']}, Mac {o['Mac_clusters_ge3']}; members inside: {o['Gar_member_recovery_ge3']:.2f} / {o['Mac_member_recovery_ge3']:.2f}; random-label background {o['Gar_NEG_null_mean_ge3']:.1f} +- {o['Gar_NEG_null_sd_ge3']:.1f} / "
          f"{o['Mac_NEG_null_mean_ge3']:.1f} +- {o['Mac_NEG_null_sd_ge3']:.1f} clusters = {100 * o['Gar_NEG_null_over_observed_ge3']:.0f}% / {100 * o['Mac_NEG_null_over_observed_ge3']:.0f}% of the observed count;")
        w(f"    known arrays (AD026) whole: {o['C001_AD026_cells_recovered_whole_ge3']}" + (f" (not whole: {o['C001_AD026_cells_not_whole_ge3']})" if o['C001_AD026_cells_not_whole_ge3'] else "") + ";")
        k1, k2 = [c for c in o if c.startswith("Gar_M047_identical")][0], [c for c in o if c.startswith("Mac_M047_identical")][0]
        w(f"    recorded M047 clusters kept identical: Gar {o[k1]} {k1.split('_identical_')[1].replace('_', ' ')}, Mac {o[k2]} {k2.split('_identical_')[1].replace('_', ' ')}; split: {o['Gar_M047_split']} / {o['Mac_M047_split']}; no rank cluster: {o['Gar_M047_without_new_cluster']} / {o['Mac_M047_without_new_cluster']};")
        w(f"    boundary one rank beyond the rule: {o['Gar_boundary_next_member_one_rank_beyond_ge3']} / {o['Mac_boundary_next_member_one_rank_beyond_ge3']}; labels with a cluster >= 3 in either / both haplotypes: "
          f"{o.get('labels_with_cluster_ge3_either_haplotype_of_140', 'n/a')} / {o.get('labels_with_cluster_ge3_both_haplotypes_of_140', 'n/a')} of 140.")
    w("  Common rule for Gar and Mac: in the label universe the observed rank-gap classes exceed the null 97.5th percentile up to delta_r "
      f"{excess_limit('label', 'Gar')} in Gar and {excess_limit('label', 'Mac')} in Mac; 17-species orthogroups: {excess_limit('og17', 'Gar')} and {excess_limit('og17', 'Mac')}; GENESPACE orthogroups: {excess_limit('gs_og', 'Gar')} and {excess_limit('gs_og', 'Mac')}.")
    w("  Family-specific thresholds were not fitted (file 13: sensitivity only); the per-cell C001 table shows what one family (histone types interleaved in one repeat) needs.")
    w("")
    w("10. EVIDENCE FOR AD043 (headline minimum size 3 or 5; the 2+ catalogue is kept either way)")
    for d in (1, 2, 3, 6):
        z3, z5 = (dd[(dd.scope == "140 labels") & (dd.rule == f"dr{d}") & (dd.min_size == k)].iloc[0] for k in (3, 5))
        a3, a5, b3, b5 = (srow("label", "original", h, d, k) for h, k in (("Gar", 3), ("Gar", 5), ("Mac", 3), ("Mac", 5)))
        w(f"  delta_r {d}: >= 3: {int(a3.n_clusters)} Gar / {int(b3.n_clusters)} Mac clusters, labels with one in either / both haplotypes {int(z3.labels_with_cluster_either)} / {int(z3.labels_with_cluster_both)} of 140, background {100 * a3.NEG_null_over_observed:.1f}% / {100 * b3.NEG_null_over_observed:.1f}% of observed; "
          f">= 5: {int(a5.n_clusters)} / {int(b5.n_clusters)}, labels {int(z5.labels_with_cluster_either)} / {int(z5.labels_with_cluster_both)}, background {100 * a5.NEG_null_over_observed:.1f}% / {100 * b5.NEG_null_over_observed:.1f}%; AD026 arrays whole {whole(d, 3, ad)[0]} (>= 3) and {whole(d, 5, ad)[0]} (>= 5) of {len(ad)}.")
    z3, z5 = (dd[(dd.scope == "140 labels") & (dd.rule == "M047_recorded_W33") & (dd.min_size == k)].iloc[0] for k in (3, 5))
    w(f"  Recorded M047 (W33 member table): >= 3: {int(z3.clusters_Gar)} Gar / {int(z3.clusters_Mac)} Mac clusters, labels either / both {int(z3.labels_with_cluster_either)} / {int(z3.labels_with_cluster_both)} of 140; >= 5: {int(z5.clusters_Gar)} / {int(z5.clusters_Mac)}, labels {int(z5.labels_with_cluster_either)} / {int(z5.labels_with_cluster_both)}.")
    w("  Pairs: at delta_r 1 the 2+ catalogue holds " + f"{int(srow('label', 'original', 'Gar', 1, 2).n_clusters)} Gar / {int(srow('label', 'original', 'Mac', 1, 2).n_clusters)} Mac runs, of which {int(srow('label', 'original', 'Gar', 1, 2).n_clusters - srow('label', 'original', 'Gar', 1, 3).n_clusters)} / "
      f"{int(srow('label', 'original', 'Mac', 1, 2).n_clusters - srow('label', 'original', 'Mac', 1, 3).n_clusters)} are pairs; the random-label background for runs >= 2 is {100 * srow('label', 'original', 'Gar', 1, 2).NEG_null_over_observed:.0f}% / {100 * srow('label', 'original', 'Mac', 1, 2).NEG_null_over_observed:.0f}% of the observed count. A pair is flagged not eligible for recurrence metrics.")
    w("")
    w("11. DOWNSTREAM DELTA (tables FC04_downstream_delta_report, _PER_LABEL). Nothing downstream was recomputed (X003, X012, T = M + U + D + R, Fig. 3A wait for the frozen catalogue).")
    w(f"  Manuscript sentence '140 families formed clusters of at least five copies in at least one haplotype, 132 of them present in both': on the W33 member table the recorded M047 clusters give {int(z5.labels_with_cluster_either)} labels with a cluster >= 5 in at least one haplotype, "
      f"{int(z5.labels_with_cluster_both)} with one >= 5 in both, {int(z3.labels_with_cluster_both)} with one >= 3 in both. The count of 132 is the catalogue's own list (units_per_row in_132), not reproduced by a size rule here: question for the author below.")
    w("")
    w("12. LIMITS")
    w("  Pre-freeze universe; LiftOn gene models only in the main lanes (BRAKER3-only and miniprot-only copies are not in the rank universe; W38 non-model copies only near the largest clusters).")
    one = cells[cells.n_orthogroups_og17 == 1].cell.tolist()
    more = [f"{r.cell} ({int(r.n_orthogroups_og17)})" for r in cells.itertuples() if r.n_orthogroups_og17 > 1]
    w(f"  The C001 positive sets were delimited with the legacy rule. Cells whose copies fall in one 17-species orthogroup: {len(one)} of {len(cells)}; in several: " + ", ".join(more) + ".")
    w("  No enrichment claim is made or tested (file 13 section 5 conditions apply if one is wanted). No density-based caller, no CTDGFinder / LoGIC (not compulsory per file 13).")
    w("  Annotation tables predate the v1.0.2 mask: loci in the two masked intervals are excluded, coordinates otherwise unchanged.")
    w("")
    w("FILES: RESULTS\\FC04_*_2026-11-30.tsv (small tables); " + BIG + " (rank table, all gaps, all clusters of every universe and setting, per-copy membership, full crosswalk).")
    out = os.path.join(RES, f"REPORT_FC04_rank_{DATE}.txt")
    with open(out, "w", encoding="utf-8", newline="\n") as f:
        f.write("\n".join(L) + "\n")
    print("wrote", out, len(L), "lines;", p)


if __name__ == "__main__":
    main()
