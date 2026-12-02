# Development evidence

Small text evidence of each development step, copied from the WL12 lanes by `tools/sync_from_lanes.py` (receipts,
verifier reports, test outputs, planted / NEG- / POS- control and regression tables; each file under 1 MB). Results
data are not copied. Figures are listed by their lane path only. The receipts give the state of each step; nothing
here upgrades it. Labels CHECK / TEST in file names mean check runs, not runs of record.

## L08: `L08_copy_catalogue_hog_graph`

| copied file | KB |
|---|---|
| [`RESULTS/RECEIPT_F-C03_hog_graph_2026-11-29.md`](L08_copy_catalogue_hog_graph/RESULTS/RECEIPT_F-C03_hog_graph_2026-11-29.md) | 136 |
| [`RESULTS/RECEIPT_L08_B4_residual_rootset_2026-12-01.md`](L08_copy_catalogue_hog_graph/RESULTS/RECEIPT_L08_B4_residual_rootset_2026-12-01.md) | 53 |
| [`RESULTS/RECEIPT_L08_fixround_2026-12-01.md`](L08_copy_catalogue_hog_graph/RESULTS/RECEIPT_L08_fixround_2026-12-01.md) | 24 |
| [`RESULTS/planted_cells_B4_2026-12-01/B4_planted_cells_reps200_core_roots_2026-12-01.tsv`](L08_copy_catalogue_hog_graph/RESULTS/planted_cells_B4_2026-12-01/B4_planted_cells_reps200_core_roots_2026-12-01.tsv) | 13 |
| [`RESULTS/planted_cells_B4_2026-12-01/B4_planted_cells_reps200_core_roots_all_configs_2026-12-01.tsv`](L08_copy_catalogue_hog_graph/RESULTS/planted_cells_B4_2026-12-01/B4_planted_cells_reps200_core_roots_all_configs_2026-12-01.tsv) | 13 |
| [`RESULTS/planted_cells_B4_2026-12-01/B4_planted_cells_reps20_any_reading_2026-12-01.tsv`](L08_copy_catalogue_hog_graph/RESULTS/planted_cells_B4_2026-12-01/B4_planted_cells_reps20_any_reading_2026-12-01.tsv) | 13 |
| [`RESULTS/planted_cells_B4_2026-12-01/B4_planted_cells_reps20_core_roots_2026-12-01.tsv`](L08_copy_catalogue_hog_graph/RESULTS/planted_cells_B4_2026-12-01/B4_planted_cells_reps20_core_roots_2026-12-01.tsv) | 13 |
| [`RESULTS/planted_cells_B4_2026-12-01/B4_planted_replicates_reps200_core_roots_2026-12-01.tsv`](L08_copy_catalogue_hog_graph/RESULTS/planted_cells_B4_2026-12-01/B4_planted_replicates_reps200_core_roots_2026-12-01.tsv) | 79 |
| [`RESULTS/planted_cells_B4_2026-12-01/B4_planted_replicates_reps200_core_roots_all_configs_2026-12-01.tsv`](L08_copy_catalogue_hog_graph/RESULTS/planted_cells_B4_2026-12-01/B4_planted_replicates_reps200_core_roots_all_configs_2026-12-01.tsv) | 79 |
| [`RESULTS/planted_cells_B4_2026-12-01/B4_planted_replicates_reps20_any_reading_2026-12-01.tsv`](L08_copy_catalogue_hog_graph/RESULTS/planted_cells_B4_2026-12-01/B4_planted_replicates_reps20_any_reading_2026-12-01.tsv) | 8 |
| [`RESULTS/planted_cells_B4_2026-12-01/B4_planted_replicates_reps20_core_roots_2026-12-01.tsv`](L08_copy_catalogue_hog_graph/RESULTS/planted_cells_B4_2026-12-01/B4_planted_replicates_reps20_core_roots_2026-12-01.tsv) | 8 |
| [`RESULTS/planted_cells_B4_2026-12-01/verifier_extra_cells_fixround/P5_extra_cells_disagreeing_replicates_reps20_seeds1_22cells.tsv`](L08_copy_catalogue_hog_graph/RESULTS/planted_cells_B4_2026-12-01/verifier_extra_cells_fixround/P5_extra_cells_disagreeing_replicates_reps20_seeds1_22cells.tsv) | 14 |
| [`RESULTS/planted_cells_B4_2026-12-01/verifier_extra_cells_fixround/P5_extra_cells_reps20_seeds1_22cells.tsv`](L08_copy_catalogue_hog_graph/RESULTS/planted_cells_B4_2026-12-01/verifier_extra_cells_fixround/P5_extra_cells_reps20_seeds1_22cells.tsv) | 9 |
| [`RESULTS/validation_TRIM_CTL_2026-11-29/B1_alternative_partitions_CTL.tsv`](L08_copy_catalogue_hog_graph/RESULTS/validation_TRIM_CTL_2026-11-29/B1_alternative_partitions_CTL.tsv) | 19 |
| [`RESULTS/validation_TRIM_CTL_2026-11-29/B1_alternative_partitions_TRIM.tsv`](L08_copy_catalogue_hog_graph/RESULTS/validation_TRIM_CTL_2026-11-29/B1_alternative_partitions_TRIM.tsv) | 6 |
| [`RESULTS/validation_TRIM_CTL_2026-11-29/B1_factor_effect_CTL.tsv`](L08_copy_catalogue_hog_graph/RESULTS/validation_TRIM_CTL_2026-11-29/B1_factor_effect_CTL.tsv) | 3 |
| [`RESULTS/validation_TRIM_CTL_2026-11-29/B1_factor_effect_TRIM.tsv`](L08_copy_catalogue_hog_graph/RESULTS/validation_TRIM_CTL_2026-11-29/B1_factor_effect_TRIM.tsv) | 3 |
| [`RESULTS/validation_TRIM_CTL_2026-11-29/B1_regression_existing_methods_CTL.tsv`](L08_copy_catalogue_hog_graph/RESULTS/validation_TRIM_CTL_2026-11-29/B1_regression_existing_methods_CTL.tsv) | 2 |
| [`RESULTS/validation_TRIM_CTL_2026-11-29/B1_regression_existing_methods_TRIM.tsv`](L08_copy_catalogue_hog_graph/RESULTS/validation_TRIM_CTL_2026-11-29/B1_regression_existing_methods_TRIM.tsv) | 2 |
| [`RESULTS/validation_TRIM_CTL_2026-11-29/B1_run_info_CTL.json`](L08_copy_catalogue_hog_graph/RESULTS/validation_TRIM_CTL_2026-11-29/B1_run_info_CTL.json) | 1 |
| [`RESULTS/validation_TRIM_CTL_2026-11-29/B1_run_info_TRIM.json`](L08_copy_catalogue_hog_graph/RESULTS/validation_TRIM_CTL_2026-11-29/B1_run_info_TRIM.json) | 1 |
| [`RESULTS/validation_TRIM_CTL_2026-11-29/B1_scheme_comparison_CTL.tsv`](L08_copy_catalogue_hog_graph/RESULTS/validation_TRIM_CTL_2026-11-29/B1_scheme_comparison_CTL.tsv) | 1 |
| [`RESULTS/validation_TRIM_CTL_2026-11-29/B1_scheme_comparison_TRIM.tsv`](L08_copy_catalogue_hog_graph/RESULTS/validation_TRIM_CTL_2026-11-29/B1_scheme_comparison_TRIM.tsv) | 1 |
| [`RESULTS/validation_TRIM_CTL_2026-11-29/B1_setting_pairs_CTL.tsv`](L08_copy_catalogue_hog_graph/RESULTS/validation_TRIM_CTL_2026-11-29/B1_setting_pairs_CTL.tsv) | 4 |
| [`RESULTS/validation_TRIM_CTL_2026-11-29/B1_setting_pairs_TRIM.tsv`](L08_copy_catalogue_hog_graph/RESULTS/validation_TRIM_CTL_2026-11-29/B1_setting_pairs_TRIM.tsv) | 4 |
| [`RESULTS/validation_TRIM_CTL_2026-11-29/B1_settings_CTL.tsv`](L08_copy_catalogue_hog_graph/RESULTS/validation_TRIM_CTL_2026-11-29/B1_settings_CTL.tsv) | 4 |
| [`RESULTS/validation_TRIM_CTL_2026-11-29/B1_settings_TRIM.tsv`](L08_copy_catalogue_hog_graph/RESULTS/validation_TRIM_CTL_2026-11-29/B1_settings_TRIM.tsv) | 2 |
| [`RESULTS/validation_TRIM_CTL_2026-11-29/B1_stability_copies_CTL.tsv`](L08_copy_catalogue_hog_graph/RESULTS/validation_TRIM_CTL_2026-11-29/B1_stability_copies_CTL.tsv) | 42 |
| [`RESULTS/validation_TRIM_CTL_2026-11-29/B1_stability_copies_TRIM.tsv`](L08_copy_catalogue_hog_graph/RESULTS/validation_TRIM_CTL_2026-11-29/B1_stability_copies_TRIM.tsv) | 66 |
| [`RESULTS/validation_TRIM_CTL_2026-11-29/B1_stability_groups_CTL.tsv`](L08_copy_catalogue_hog_graph/RESULTS/validation_TRIM_CTL_2026-11-29/B1_stability_groups_CTL.tsv) | 44 |
| [`RESULTS/validation_TRIM_CTL_2026-11-29/B1_stability_groups_TRIM.tsv`](L08_copy_catalogue_hog_graph/RESULTS/validation_TRIM_CTL_2026-11-29/B1_stability_groups_TRIM.tsv) | 11 |
| [`RESULTS/validation_TRIM_CTL_2026-11-29/B6_7sp_resolved_trees_CTL.tsv`](L08_copy_catalogue_hog_graph/RESULTS/validation_TRIM_CTL_2026-11-29/B6_7sp_resolved_trees_CTL.tsv) | 8 |
| [`RESULTS/validation_TRIM_CTL_2026-11-29/B6_7sp_resolved_trees_TRIM.tsv`](L08_copy_catalogue_hog_graph/RESULTS/validation_TRIM_CTL_2026-11-29/B6_7sp_resolved_trees_TRIM.tsv) | 6 |
| [`RESULTS/validation_TRIM_CTL_2026-11-29/B6_disagreement_by_cause_CTL.tsv`](L08_copy_catalogue_hog_graph/RESULTS/validation_TRIM_CTL_2026-11-29/B6_disagreement_by_cause_CTL.tsv) | 6 |
| [`RESULTS/validation_TRIM_CTL_2026-11-29/B6_disagreement_by_cause_TRIM.tsv`](L08_copy_catalogue_hog_graph/RESULTS/validation_TRIM_CTL_2026-11-29/B6_disagreement_by_cause_TRIM.tsv) | 6 |
| [`RESULTS/validation_TRIM_CTL_2026-11-29/B6_genespace_id_crosswalk_REAL_2026-11-29.tsv`](L08_copy_catalogue_hog_graph/RESULTS/validation_TRIM_CTL_2026-11-29/B6_genespace_id_crosswalk_REAL_2026-11-29.tsv) | 200 |
| [`RESULTS/validation_TRIM_CTL_2026-11-29/B6_genespace_id_crosswalk_REAL_summary_2026-11-29.tsv`](L08_copy_catalogue_hog_graph/RESULTS/validation_TRIM_CTL_2026-11-29/B6_genespace_id_crosswalk_REAL_summary_2026-11-29.tsv) | 1 |
| [`RESULTS/validation_TRIM_CTL_2026-11-29/B6_run_info.json`](L08_copy_catalogue_hog_graph/RESULTS/validation_TRIM_CTL_2026-11-29/B6_run_info.json) | 9 |
| [`RESULTS/validation_TRIM_CTL_2026-11-29/B6_scheme_comparison_at_nodes_CTL.tsv`](L08_copy_catalogue_hog_graph/RESULTS/validation_TRIM_CTL_2026-11-29/B6_scheme_comparison_at_nodes_CTL.tsv) | 5 |
| [`RESULTS/validation_TRIM_CTL_2026-11-29/B6_scheme_comparison_at_nodes_TRIM.tsv`](L08_copy_catalogue_hog_graph/RESULTS/validation_TRIM_CTL_2026-11-29/B6_scheme_comparison_at_nodes_TRIM.tsv) | 5 |
| [`RESULTS/validation_TRIM_CTL_2026-11-29/REPORT_HOG_validation_TRIM_CTL_2026-11-29.txt`](L08_copy_catalogue_hog_graph/RESULTS/validation_TRIM_CTL_2026-11-29/REPORT_HOG_validation_TRIM_CTL_2026-11-29.txt) | 9 |
| [`VERIFY_L08_B4_fix_2026-12-01/VERIFY_REPORT_L08_B4_fix_2026-12-01.md`](L08_copy_catalogue_hog_graph/VERIFY_L08_B4_fix_2026-12-01/VERIFY_REPORT_L08_B4_fix_2026-12-01.md) | 16 |

## L19: `L19_FC04_rank_first_clusters`

| copied file | KB |
|---|---|
| [`RECEIPT_F-C04_2026-11-30.md`](L19_FC04_rank_first_clusters/RECEIPT_F-C04_2026-11-30.md) | 27 |
| [`RESULTS/FC04_control_C001_cells_2026-11-30.tsv`](L19_FC04_rank_first_clusters/RESULTS/FC04_control_C001_cells_2026-11-30.tsv) | 9 |
| [`RESULTS/FC04_control_results_2026-11-30.tsv`](L19_FC04_rank_first_clusters/RESULTS/FC04_control_results_2026-11-30.tsv) | 259 |
| [`RESULTS/REPORT_FC04_rank_2026-11-30.txt`](L19_FC04_rank_first_clusters/RESULTS/REPORT_FC04_rank_2026-11-30.txt) | 27 |

## L20: `L20_FC05_correspondence_controls`

| copied file | KB |
|---|---|
| [`RECEIPT_F-C05_2026-11-30.md`](L20_FC05_correspondence_controls/RECEIPT_F-C05_2026-11-30.md) | 16 |
| [`RESULTS/FC05_controls_by_cluster_setting_2026-11-30.tsv`](L20_FC05_correspondence_controls/RESULTS/FC05_controls_by_cluster_setting_2026-11-30.tsv) | 384 |
| [`RESULTS/REPORT_FC05_controls_2026-11-30.txt`](L20_FC05_correspondence_controls/RESULTS/REPORT_FC05_controls_2026-11-30.txt) | 20 |
| [`RESULTS/regression_vs_W32_2026-11-30.json`](L20_FC05_correspondence_controls/RESULTS/regression_vs_W32_2026-11-30.json) | 1 |
| [`RESULTS/test_output_2026-11-30.txt`](L20_FC05_correspondence_controls/RESULTS/test_output_2026-11-30.txt) | 3 |

## L21: `L21_FC09_cluster_architecture`

| copied file | KB |
|---|---|
| [`RECEIPT_F-C09_2026-11-30.md`](L21_FC09_cluster_architecture/RECEIPT_F-C09_2026-11-30.md) | 45 |
| [`RECEIPT_L21_additions_2026-12-01.md`](L21_FC09_cluster_architecture/RECEIPT_L21_additions_2026-12-01.md) | 28 |
| [`RECEIPT_L21_additions_fix_round_2026-12-01.md`](L21_FC09_cluster_architecture/RECEIPT_L21_additions_fix_round_2026-12-01.md) | 22 |
| [`RESULTS/REPORT_FC09_cluster_architecture_first_runs_2026-11-30.txt`](L21_FC09_cluster_architecture/RESULTS/REPORT_FC09_cluster_architecture_first_runs_2026-11-30.txt) | 61 |
| [`RESULTS/controls/architecture_control_results.tsv`](L21_FC09_cluster_architecture/RESULTS/controls/architecture_control_results.tsv) | 21 |
| [`RESULTS/receipt_item_table.md`](L21_FC09_cluster_architecture/RESULTS/receipt_item_table.md) | 13 |

Figures (not copied; lane path under `F:\data\_WL_GFC_SD_closure_2026-11-29\L21_FC09_cluster_architecture\`):

- `RESULTS/FIGURE_by_coordinator/FIGURE_cluster_architecture_record_DRAFT_2026-12-01.pdf` (140 KB)
- `RESULTS/FIGURE_by_coordinator/FIGURE_cluster_architecture_record_DRAFT_2026-12-01.png` (1268 KB)
- `RESULTS/FIGURE_by_coordinator/FIGURE_cluster_architecture_record_DRAFT_2026-12-01_preview.png` (380 KB)
- `RESULTS/run_FC04_rank_gap1/figures/FigS_cluster_architecture_controls_2026-11-30.pdf` (37 KB)
- `RESULTS/run_FC04_rank_gap1/figures/FigS_cluster_architecture_controls_2026-11-30.png` (924 KB)
- `RESULTS/run_FC04_rank_gap1/figures/FigS_cluster_architecture_sensitivity_2026-11-30.pdf` (55 KB)
- `RESULTS/run_FC04_rank_gap1/figures/FigS_cluster_architecture_sensitivity_2026-11-30.png` (957 KB)
- `RESULTS/run_FC04_rank_gap1/figures/Fig_cluster_architecture_homologous_comparison_2026-11-30.pdf` (41 KB)
- `RESULTS/run_FC04_rank_gap1/figures/Fig_cluster_architecture_homologous_comparison_2026-11-30.png` (699 KB)
- `RESULTS/run_FC04_rank_gap1/figures/Fig_cluster_architecture_ordination_and_loci_2026-11-30.pdf` (53 KB)
- `RESULTS/run_FC04_rank_gap1/figures/Fig_cluster_architecture_ordination_and_loci_2026-11-30.png` (1500 KB)
- `RESULTS/run_FC04_rank_gap1/figures/Fig_cluster_architecture_overlays_2026-11-30.pdf` (49 KB)
- `RESULTS/run_FC04_rank_gap1/figures/Fig_cluster_architecture_overlays_2026-11-30.png` (1078 KB)
- `RESULTS/run_FC04_rank_gap1/figures/Gallery_cluster_paths_one_page_per_cluster_2026-11-30.pdf` (2960 KB)
- `RESULTS/run_FC04_rank_gap1/figures/Gallery_cluster_paths_one_page_per_cluster_2026-11-30_example_page.png` (133 KB)
- `RESULTS/run_FC04_rank_gap2/figures/FigS_cluster_architecture_controls_2026-11-30.pdf` (37 KB)
- `RESULTS/run_FC04_rank_gap2/figures/FigS_cluster_architecture_controls_2026-11-30.png` (927 KB)
- `RESULTS/run_FC04_rank_gap2/figures/FigS_cluster_architecture_sensitivity_2026-11-30.pdf` (55 KB)
- `RESULTS/run_FC04_rank_gap2/figures/FigS_cluster_architecture_sensitivity_2026-11-30.png` (948 KB)
- `RESULTS/run_FC04_rank_gap2/figures/Fig_cluster_architecture_homologous_comparison_2026-11-30.pdf` (42 KB)
- `RESULTS/run_FC04_rank_gap2/figures/Fig_cluster_architecture_homologous_comparison_2026-11-30.png` (738 KB)
- `RESULTS/run_FC04_rank_gap2/figures/Fig_cluster_architecture_ordination_and_loci_2026-11-30.pdf` (56 KB)
- `RESULTS/run_FC04_rank_gap2/figures/Fig_cluster_architecture_ordination_and_loci_2026-11-30.png` (1577 KB)
- `RESULTS/run_FC04_rank_gap2/figures/Fig_cluster_architecture_overlays_2026-11-30.pdf` (50 KB)
- `RESULTS/run_FC04_rank_gap2/figures/Fig_cluster_architecture_overlays_2026-11-30.png` (1062 KB)
- `RESULTS/run_FC04_rank_gap2/figures/Gallery_cluster_paths_one_page_per_cluster_2026-11-30.pdf` (2888 KB)
- `RESULTS/run_FC04_rank_gap2/figures/Gallery_cluster_paths_one_page_per_cluster_2026-11-30_example_page.png` (145 KB)
- `RESULTS/run_FC04_rank_gap3/figures/FigS_cluster_architecture_controls_2026-11-30.pdf` (37 KB)
- `RESULTS/run_FC04_rank_gap3/figures/FigS_cluster_architecture_controls_2026-11-30.png` (924 KB)
- `RESULTS/run_FC04_rank_gap3/figures/FigS_cluster_architecture_sensitivity_2026-11-30.pdf` (55 KB)
- `RESULTS/run_FC04_rank_gap3/figures/FigS_cluster_architecture_sensitivity_2026-11-30.png` (984 KB)
- `RESULTS/run_FC04_rank_gap3/figures/Fig_cluster_architecture_homologous_comparison_2026-11-30.pdf` (42 KB)
- `RESULTS/run_FC04_rank_gap3/figures/Fig_cluster_architecture_homologous_comparison_2026-11-30.png` (731 KB)
- `RESULTS/run_FC04_rank_gap3/figures/Fig_cluster_architecture_ordination_and_loci_2026-11-30.pdf` (65 KB)
- `RESULTS/run_FC04_rank_gap3/figures/Fig_cluster_architecture_ordination_and_loci_2026-11-30.png` (1587 KB)
- `RESULTS/run_FC04_rank_gap3/figures/Fig_cluster_architecture_overlays_2026-11-30.pdf` (50 KB)
- `RESULTS/run_FC04_rank_gap3/figures/Fig_cluster_architecture_overlays_2026-11-30.png` (1040 KB)
- `RESULTS/run_FC04_rank_gap3/figures/Gallery_cluster_paths_one_page_per_cluster_2026-11-30.pdf` (2819 KB)
- `RESULTS/run_FC04_rank_gap3/figures/Gallery_cluster_paths_one_page_per_cluster_2026-11-30_example_page.png` (145 KB)
- `RESULTS/run_W32_gap500kb_baseline/figures/FigS_cluster_architecture_controls_2026-11-30.pdf` (37 KB)
- `RESULTS/run_W32_gap500kb_baseline/figures/FigS_cluster_architecture_controls_2026-11-30.png` (924 KB)
- `RESULTS/run_W32_gap500kb_baseline/figures/FigS_cluster_architecture_sensitivity_2026-11-30.pdf` (55 KB)
- `RESULTS/run_W32_gap500kb_baseline/figures/FigS_cluster_architecture_sensitivity_2026-11-30.png` (980 KB)
- `RESULTS/run_W32_gap500kb_baseline/figures/Fig_cluster_architecture_homologous_comparison_2026-11-30.pdf` (43 KB)
- `RESULTS/run_W32_gap500kb_baseline/figures/Fig_cluster_architecture_homologous_comparison_2026-11-30.png` (745 KB)
- `RESULTS/run_W32_gap500kb_baseline/figures/Fig_cluster_architecture_ordination_and_loci_2026-11-30.pdf` (60 KB)
- `RESULTS/run_W32_gap500kb_baseline/figures/Fig_cluster_architecture_ordination_and_loci_2026-11-30.png` (1638 KB)
- `RESULTS/run_W32_gap500kb_baseline/figures/Fig_cluster_architecture_overlays_2026-11-30.pdf` (53 KB)
- `RESULTS/run_W32_gap500kb_baseline/figures/Fig_cluster_architecture_overlays_2026-11-30.png` (1113 KB)
- `RESULTS/run_W32_gap500kb_baseline/figures/Gallery_cluster_paths_one_page_per_cluster_2026-11-30.pdf` (3200 KB)
- `RESULTS/run_W32_gap500kb_baseline/figures/Gallery_cluster_paths_one_page_per_cluster_2026-11-30_example_page.png` (144 KB)

## L22: `L22_FC10_microsynteny_hog_glyphs`

| copied file | KB |
|---|---|
| [`RECEIPT_F-C10_2026-11-30.md`](L22_FC10_microsynteny_hog_glyphs/RECEIPT_F-C10_2026-11-30.md) | 15 |
| [`RECEIPT_L22_fixround_2026-12-01.md`](L22_FC10_microsynteny_hog_glyphs/RECEIPT_L22_fixround_2026-12-01.md) | 11 |
| [`RECEIPT_L22_provenance_table_2026-12-01.md`](L22_FC10_microsynteny_hog_glyphs/RECEIPT_L22_provenance_table_2026-12-01.md) | 3 |
| [`RECEIPT_L22_round_2026-12-01.md`](L22_FC10_microsynteny_hog_glyphs/RECEIPT_L22_round_2026-12-01.md) | 11 |
| [`RESULTS/TEST_OUTPUT_fixture_tests_2026-11-30.txt`](L22_FC10_microsynteny_hog_glyphs/RESULTS/TEST_OUTPUT_fixture_tests_2026-11-30.txt) | 2 |
| [`RESULTS/TEST_OUTPUT_fixture_tests_2026-12-01.txt`](L22_FC10_microsynteny_hog_glyphs/RESULTS/TEST_OUTPUT_fixture_tests_2026-12-01.txt) | 7 |
| [`RESULTS/TEST_OUTPUT_fixture_tests_fixround_2026-12-01.txt`](L22_FC10_microsynteny_hog_glyphs/RESULTS/TEST_OUTPUT_fixture_tests_fixround_2026-12-01.txt) | 8 |
| [`VERIFY_L22_2026-12-01/TEST_OUTPUT_lane_suite_verify_2026-12-01.txt`](L22_FC10_microsynteny_hog_glyphs/VERIFY_L22_2026-12-01/TEST_OUTPUT_lane_suite_verify_2026-12-01.txt) | 7 |
| [`VERIFY_L22_2026-12-01/VERIFY_REPORT_L22_2026-12-01.md`](L22_FC10_microsynteny_hog_glyphs/VERIFY_L22_2026-12-01/VERIFY_REPORT_L22_2026-12-01.md) | 17 |

Figures (not copied; lane path under `F:\data\_WL_GFC_SD_closure_2026-11-29\L22_FC10_microsynteny_hog_glyphs\`):

- `RESULTS/main_facet_candidates/CTL/FC10_main_facet_CTL_CTL_P01_2026-11-30.pdf` (96 KB)
- `RESULTS/main_facet_candidates/CTL/FC10_main_facet_CTL_CTL_P01_2026-11-30.png` (383 KB)
- `RESULTS/main_facet_candidates/CTL/FC10_main_facet_CTL_CTL_P01_2026-11-30.svg` (232 KB)
- `RESULTS/main_facet_candidates/TRIM/FC10_main_facet_TRIM_TRIM_P01_2026-11-30.pdf` (82 KB)
- `RESULTS/main_facet_candidates/TRIM/FC10_main_facet_TRIM_TRIM_P01_2026-11-30.png` (314 KB)
- `RESULTS/main_facet_candidates/TRIM/FC10_main_facet_TRIM_TRIM_P01_2026-11-30.svg` (131 KB)
- `VERIFY_L22_2026-12-01/rerender/R1_small_TRIM_LG20_LG11/R1_small_TRIM_AFTER_diagnostic_mode_2026-12-01.pdf` (79 KB)
- `VERIFY_L22_2026-12-01/rerender/R1_small_TRIM_LG20_LG11/R1_small_TRIM_AFTER_diagnostic_mode_2026-12-01.png` (1105 KB)
- `VERIFY_L22_2026-12-01/rerender/R1_small_TRIM_LG20_LG11/R1_small_TRIM_AFTER_manuscript_mode_2026-12-01.pdf` (73 KB)
- `VERIFY_L22_2026-12-01/rerender/R1_small_TRIM_LG20_LG11/R1_small_TRIM_AFTER_manuscript_mode_2026-12-01.png` (1728 KB)
- `VERIFY_L22_2026-12-01/rerender/R1_small_TRIM_LG20_LG11/R1_small_TRIM_BEFORE_AFTER_2pages_2026-12-01.pdf` (2011 KB)
- `VERIFY_L22_2026-12-01/rerender/R2_fig3C_TRIM16_LG02_LG08/Fig3C_DRAFT_layout_a_full_width_2026-12-01.pdf` (90 KB)
- `VERIFY_L22_2026-12-01/rerender/R2_fig3C_TRIM16_LG02_LG08/Fig3C_DRAFT_layout_a_full_width_2026-12-01.png` (3107 KB)
- `VERIFY_L22_2026-12-01/rerender/R2_fig3C_TRIM16_LG02_LG08/Fig3C_DRAFT_layout_b_fragments_0_genes_between_2026-12-01.pdf` (83 KB)
- `VERIFY_L22_2026-12-01/rerender/R2_fig3C_TRIM16_LG02_LG08/Fig3C_DRAFT_layout_b_fragments_0_genes_between_2026-12-01.png` (2313 KB)
- `VERIFY_L22_2026-12-01/rerender/R2_fig3C_TRIM16_LG02_LG08/Fig3C_DRAFT_layout_b_fragments_1_genes_between_2026-12-01.pdf` (86 KB)
- `VERIFY_L22_2026-12-01/rerender/R2_fig3C_TRIM16_LG02_LG08/Fig3C_DRAFT_layout_b_fragments_1_genes_between_2026-12-01.png` (2542 KB)
- `VERIFY_L22_2026-12-01/rerender/R2_fig3C_TRIM16_LG02_LG08/Fig3C_DRAFT_layout_b_fragments_2_genes_between_2026-12-01.pdf` (87 KB)
- `VERIFY_L22_2026-12-01/rerender/R2_fig3C_TRIM16_LG02_LG08/Fig3C_DRAFT_layout_b_fragments_2_genes_between_2026-12-01.png` (2502 KB)

## L35: `L35_HOGweave_cluster_matrices_network`

| copied file | KB |
|---|---|
| [`RESULTS/CHECK_L14_CHECK_13taxa_2026-12-01/NEG_group_label_shuffle_CTL_CHECK_L14_CHECK_13taxa_2026-12-01_2026-12-01.tsv`](L35_HOGweave_cluster_matrices_network/RESULTS/CHECK_L14_CHECK_13taxa_2026-12-01/NEG_group_label_shuffle_CTL_CHECK_L14_CHECK_13taxa_2026-12-01_2026-12-01.tsv) | 8 |
| [`RESULTS/CHECK_L14_CHECK_13taxa_2026-12-01/NEG_group_label_shuffle_TRIM_CHECK_L14_CHECK_13taxa_2026-12-01_2026-12-01.tsv`](L35_HOGweave_cluster_matrices_network/RESULTS/CHECK_L14_CHECK_13taxa_2026-12-01/NEG_group_label_shuffle_TRIM_CHECK_L14_CHECK_13taxa_2026-12-01_2026-12-01.tsv) | 8 |
| [`RESULTS/CHECK_L14_CHECK_13taxa_2026-12-01/NEG_occupancy_label_shuffle_CTL_CHECK_L14_CHECK_13taxa_2026-12-01_2026-12-01.tsv`](L35_HOGweave_cluster_matrices_network/RESULTS/CHECK_L14_CHECK_13taxa_2026-12-01/NEG_occupancy_label_shuffle_CTL_CHECK_L14_CHECK_13taxa_2026-12-01_2026-12-01.tsv) | 7 |
| [`RESULTS/CHECK_L14_CHECK_13taxa_2026-12-01/NEG_occupancy_label_shuffle_TRIM_CHECK_L14_CHECK_13taxa_2026-12-01_2026-12-01.tsv`](L35_HOGweave_cluster_matrices_network/RESULTS/CHECK_L14_CHECK_13taxa_2026-12-01/NEG_occupancy_label_shuffle_TRIM_CHECK_L14_CHECK_13taxa_2026-12-01_2026-12-01.tsv) | 7 |
| [`RESULTS/CHECK_L14_CHECK_T1_17taxa_2026-12-01/NEG_group_label_shuffle_CTL_CHECK_L14_CHECK_T1_17taxa_2026-12-01_2026-12-01.tsv`](L35_HOGweave_cluster_matrices_network/RESULTS/CHECK_L14_CHECK_T1_17taxa_2026-12-01/NEG_group_label_shuffle_CTL_CHECK_L14_CHECK_T1_17taxa_2026-12-01_2026-12-01.tsv) | 8 |
| [`RESULTS/CHECK_L14_CHECK_T1_17taxa_2026-12-01/NEG_group_label_shuffle_TRIM_CHECK_L14_CHECK_T1_17taxa_2026-12-01_2026-12-01.tsv`](L35_HOGweave_cluster_matrices_network/RESULTS/CHECK_L14_CHECK_T1_17taxa_2026-12-01/NEG_group_label_shuffle_TRIM_CHECK_L14_CHECK_T1_17taxa_2026-12-01_2026-12-01.tsv) | 8 |
| [`RESULTS/CHECK_L14_CHECK_T1_17taxa_2026-12-01/NEG_occupancy_label_shuffle_CTL_CHECK_L14_CHECK_T1_17taxa_2026-12-01_2026-12-01.tsv`](L35_HOGweave_cluster_matrices_network/RESULTS/CHECK_L14_CHECK_T1_17taxa_2026-12-01/NEG_occupancy_label_shuffle_CTL_CHECK_L14_CHECK_T1_17taxa_2026-12-01_2026-12-01.tsv) | 7 |
| [`RESULTS/CHECK_L14_CHECK_T1_17taxa_2026-12-01/NEG_occupancy_label_shuffle_TRIM_CHECK_L14_CHECK_T1_17taxa_2026-12-01_2026-12-01.tsv`](L35_HOGweave_cluster_matrices_network/RESULTS/CHECK_L14_CHECK_T1_17taxa_2026-12-01/NEG_occupancy_label_shuffle_TRIM_CHECK_L14_CHECK_T1_17taxa_2026-12-01_2026-12-01.tsv) | 7 |
| [`RESULTS/CHECK_L14_CHECK_T2_2026-12-01/NEG_group_label_shuffle_CTL_CHECK_L14_CHECK_T2_2026-12-01_2026-12-01.tsv`](L35_HOGweave_cluster_matrices_network/RESULTS/CHECK_L14_CHECK_T2_2026-12-01/NEG_group_label_shuffle_CTL_CHECK_L14_CHECK_T2_2026-12-01_2026-12-01.tsv) | 8 |
| [`RESULTS/CHECK_L14_CHECK_T2_2026-12-01/NEG_group_label_shuffle_TRIM_CHECK_L14_CHECK_T2_2026-12-01_2026-12-01.tsv`](L35_HOGweave_cluster_matrices_network/RESULTS/CHECK_L14_CHECK_T2_2026-12-01/NEG_group_label_shuffle_TRIM_CHECK_L14_CHECK_T2_2026-12-01_2026-12-01.tsv) | 8 |
| [`RESULTS/CHECK_L14_CHECK_T2_2026-12-01/NEG_occupancy_label_shuffle_CTL_CHECK_L14_CHECK_T2_2026-12-01_2026-12-01.tsv`](L35_HOGweave_cluster_matrices_network/RESULTS/CHECK_L14_CHECK_T2_2026-12-01/NEG_occupancy_label_shuffle_CTL_CHECK_L14_CHECK_T2_2026-12-01_2026-12-01.tsv) | 7 |
| [`RESULTS/CHECK_L14_CHECK_T2_2026-12-01/NEG_occupancy_label_shuffle_TRIM_CHECK_L14_CHECK_T2_2026-12-01_2026-12-01.tsv`](L35_HOGweave_cluster_matrices_network/RESULTS/CHECK_L14_CHECK_T2_2026-12-01/NEG_occupancy_label_shuffle_TRIM_CHECK_L14_CHECK_T2_2026-12-01_2026-12-01.tsv) | 7 |
| [`RESULTS/CHECK_TEST_SMOKE_L08fix_2026-12-01/NEG_group_label_shuffle_CTL_CHECK_TEST_SMOKE_L08fix_2026-12-01_2026-12-01.tsv`](L35_HOGweave_cluster_matrices_network/RESULTS/CHECK_TEST_SMOKE_L08fix_2026-12-01/NEG_group_label_shuffle_CTL_CHECK_TEST_SMOKE_L08fix_2026-12-01_2026-12-01.tsv) | 7 |
| [`RESULTS/CHECK_TEST_SMOKE_L08fix_2026-12-01/NEG_group_label_shuffle_TRIM_CHECK_TEST_SMOKE_L08fix_2026-12-01_2026-12-01.tsv`](L35_HOGweave_cluster_matrices_network/RESULTS/CHECK_TEST_SMOKE_L08fix_2026-12-01/NEG_group_label_shuffle_TRIM_CHECK_TEST_SMOKE_L08fix_2026-12-01_2026-12-01.tsv) | 7 |
| [`RESULTS/CHECK_TEST_SMOKE_L08fix_2026-12-01/NEG_occupancy_label_shuffle_CTL_CHECK_TEST_SMOKE_L08fix_2026-12-01_2026-12-01.tsv`](L35_HOGweave_cluster_matrices_network/RESULTS/CHECK_TEST_SMOKE_L08fix_2026-12-01/NEG_occupancy_label_shuffle_CTL_CHECK_TEST_SMOKE_L08fix_2026-12-01_2026-12-01.tsv) | 6 |
| [`RESULTS/CHECK_TEST_SMOKE_L08fix_2026-12-01/NEG_occupancy_label_shuffle_TRIM_CHECK_TEST_SMOKE_L08fix_2026-12-01_2026-12-01.tsv`](L35_HOGweave_cluster_matrices_network/RESULTS/CHECK_TEST_SMOKE_L08fix_2026-12-01/NEG_occupancy_label_shuffle_TRIM_CHECK_TEST_SMOKE_L08fix_2026-12-01_2026-12-01.tsv) | 6 |
| [`RESULTS/CONTROLS_correspondence_2026-12-01.tsv`](L35_HOGweave_cluster_matrices_network/RESULTS/CONTROLS_correspondence_2026-12-01.tsv) | 8 |
| [`RESULTS/RECEIPT_L35_2026-12-01.md`](L35_HOGweave_cluster_matrices_network/RESULTS/RECEIPT_L35_2026-12-01.md) | 19 |
| [`RESULTS/RECEIPT_L35_fix_round2_2026-12-01.md`](L35_HOGweave_cluster_matrices_network/RESULTS/RECEIPT_L35_fix_round2_2026-12-01.md) | 18 |
| [`RESULTS/RECEIPT_L35_fixround_2026-12-01.md`](L35_HOGweave_cluster_matrices_network/RESULTS/RECEIPT_L35_fixround_2026-12-01.md) | 17 |
| [`RESULTS/REGRESSION_TMUDR_vs_W34_ruleB_2026-12-01.tsv`](L35_HOGweave_cluster_matrices_network/RESULTS/REGRESSION_TMUDR_vs_W34_ruleB_2026-12-01.tsv) | 29 |
| [`RESULTS/REGRESSION_components_vs_L20_2026-12-01.tsv`](L35_HOGweave_cluster_matrices_network/RESULTS/REGRESSION_components_vs_L20_2026-12-01.tsv) | 1 |
| [`RESULTS/test_output_2026-12-01.txt`](L35_HOGweave_cluster_matrices_network/RESULTS/test_output_2026-12-01.txt) | 4 |
| [`RESULTS/test_output_fix_round2_2026-12-01.txt`](L35_HOGweave_cluster_matrices_network/RESULTS/test_output_fix_round2_2026-12-01.txt) | 12 |
| [`RESULTS/test_output_fixround_2026-12-01.txt`](L35_HOGweave_cluster_matrices_network/RESULTS/test_output_fixround_2026-12-01.txt) | 8 |
| [`VERIFY_L35_2026-12-01/VERIFY_NEG_adjacent_locus_window_2026-12-01.tsv`](L35_HOGweave_cluster_matrices_network/VERIFY_L35_2026-12-01/VERIFY_NEG_adjacent_locus_window_2026-12-01.tsv) | 1 |
| [`VERIFY_L35_2026-12-01/VERIFY_REPORT_L35_2026-12-01.md`](L35_HOGweave_cluster_matrices_network/VERIFY_L35_2026-12-01/VERIFY_REPORT_L35_2026-12-01.md) | 11 |
| [`VERIFY_L35_2026-12-01/VERIFY_probe2_output.txt`](L35_HOGweave_cluster_matrices_network/VERIFY_L35_2026-12-01/VERIFY_probe2_output.txt) | 7 |
| [`VERIFY_L35_2026-12-01/VERIFY_probe_tables_CHECK_L14_CHECK_T1_17taxa_2026-12-01.txt`](L35_HOGweave_cluster_matrices_network/VERIFY_L35_2026-12-01/VERIFY_probe_tables_CHECK_L14_CHECK_T1_17taxa_2026-12-01.txt) | 11 |
| [`VERIFY_L35_2026-12-01/VERIFY_real_window_fallback_2026-12-01.txt`](L35_HOGweave_cluster_matrices_network/VERIFY_L35_2026-12-01/VERIFY_real_window_fallback_2026-12-01.txt) | 6 |
| [`VERIFY_L35_2026-12-01/VERIFY_species_only_counterpart_CTL_CHECK_L14_CHECK_T1_17taxa_2026-12-01.tsv`](L35_HOGweave_cluster_matrices_network/VERIFY_L35_2026-12-01/VERIFY_species_only_counterpart_CTL_CHECK_L14_CHECK_T1_17taxa_2026-12-01.tsv) | 1 |
| [`VERIFY_L35_2026-12-01/VERIFY_species_only_counterpart_TRIM_CHECK_L14_CHECK_T1_17taxa_2026-12-01.tsv`](L35_HOGweave_cluster_matrices_network/VERIFY_L35_2026-12-01/VERIFY_species_only_counterpart_TRIM_CHECK_L14_CHECK_T1_17taxa_2026-12-01.tsv) | 3 |
| [`VERIFY_L35_2026-12-01/VERIFY_test_tail_2026-12-01.txt`](L35_HOGweave_cluster_matrices_network/VERIFY_L35_2026-12-01/VERIFY_test_tail_2026-12-01.txt) | 1 |

Figures (not copied; lane path under `F:\data\_WL_GFC_SD_closure_2026-11-29\L35_HOGweave_cluster_matrices_network\`):

- `RESULTS/EXPLORE_by_coordinator/EXPLORE_copy_number_dimensions_2026-12-01.pdf` (180 KB)
- `RESULTS/EXPLORE_by_coordinator/EXPLORE_page10_2026-12-01.png` (93 KB)
- `RESULTS/EXPLORE_by_coordinator/EXPLORE_page11_2026-12-01.png` (62 KB)
- `RESULTS/EXPLORE_by_coordinator/EXPLORE_page1_2026-12-01.png` (146 KB)
- `RESULTS/EXPLORE_by_coordinator/EXPLORE_page2_2026-12-01.png` (108 KB)
- `RESULTS/EXPLORE_by_coordinator/EXPLORE_page3_2026-12-01.png` (125 KB)
- `RESULTS/EXPLORE_by_coordinator/EXPLORE_page4_2026-12-01.png` (83 KB)
- `RESULTS/EXPLORE_by_coordinator/EXPLORE_page5_2026-12-01.png` (64 KB)
- `RESULTS/EXPLORE_by_coordinator/EXPLORE_page6_2026-12-01.png` (67 KB)
- `RESULTS/EXPLORE_by_coordinator/EXPLORE_page7_2026-12-01.png` (120 KB)
- `RESULTS/EXPLORE_by_coordinator/EXPLORE_page8_2026-12-01.png` (83 KB)
- `RESULTS/EXPLORE_by_coordinator/EXPLORE_page9_2026-12-01.png` (95 KB)
- `RESULTS/EXPLORE_by_coordinator/EXPLORE_round2_copy_number_dimensions_2026-12-01.pdf` (102 KB)
- `RESULTS/FIGURE_by_coordinator/FIGURE_GFC09_spatial_decomposition_DRAFT_2026-12-01.pdf` (62 KB)
- `RESULTS/FIGURE_by_coordinator/FIGURE_GFC09_spatial_decomposition_DRAFT_2026-12-01_150dpi.png` (187 KB)
- `RESULTS/FIGURE_by_coordinator/FIGURE_GFC09_spatial_decomposition_DRAFT_2026-12-01_300dpi.png` (433 KB)
- `RESULTS/FIGURE_by_coordinator/hires_2026-12-02/FIGURE_GFC09_spatial_decomposition_DRAFT_2026-12-01_400dpi.png` (600 KB)
- `RESULTS/FIGURE_by_coordinator/matrices_network_CHECK_L14_CHECK_T1_17taxa_2026-12-01/FIGURE_cluster_network_CTL_CHECK_L14_CHECK_T1_17taxa_2026-12-01.pdf` (66 KB)
- `RESULTS/FIGURE_by_coordinator/matrices_network_CHECK_L14_CHECK_T1_17taxa_2026-12-01/FIGURE_cluster_network_CTL_CHECK_L14_CHECK_T1_17taxa_2026-12-01.png` (411 KB)
- `RESULTS/FIGURE_by_coordinator/matrices_network_CHECK_L14_CHECK_T1_17taxa_2026-12-01/FIGURE_cluster_network_TRIM_CHECK_L14_CHECK_T1_17taxa_2026-12-01.pdf` (68 KB)
- `RESULTS/FIGURE_by_coordinator/matrices_network_CHECK_L14_CHECK_T1_17taxa_2026-12-01/FIGURE_cluster_network_TRIM_CHECK_L14_CHECK_T1_17taxa_2026-12-01.png` (379 KB)
- `RESULTS/FIGURE_by_coordinator/matrices_network_CHECK_L14_CHECK_T1_17taxa_2026-12-01/FIGURE_cluster_x_OG_beside_group_CTL_CHECK_L14_CHECK_T1_17taxa_2026-12-01.pdf` (58 KB)
- `RESULTS/FIGURE_by_coordinator/matrices_network_CHECK_L14_CHECK_T1_17taxa_2026-12-01/FIGURE_cluster_x_OG_beside_group_CTL_CHECK_L14_CHECK_T1_17taxa_2026-12-01.png` (264 KB)
- `RESULTS/FIGURE_by_coordinator/matrices_network_CHECK_L14_CHECK_T1_17taxa_2026-12-01/FIGURE_cluster_x_OG_beside_group_TRIM_CHECK_L14_CHECK_T1_17taxa_2026-12-01.pdf` (61 KB)
- `RESULTS/FIGURE_by_coordinator/matrices_network_CHECK_L14_CHECK_T1_17taxa_2026-12-01/FIGURE_cluster_x_OG_beside_group_TRIM_CHECK_L14_CHECK_T1_17taxa_2026-12-01.png` (256 KB)
- `RESULTS/FIGURE_by_coordinator/matrices_network_CHECK_L14_CHECK_T1_17taxa_2026-12-01/FIGURE_cluster_x_group_matrix_CTL_CHECK_L14_CHECK_T1_17taxa_2026-12-01.pdf` (55 KB)
- `RESULTS/FIGURE_by_coordinator/matrices_network_CHECK_L14_CHECK_T1_17taxa_2026-12-01/FIGURE_cluster_x_group_matrix_CTL_CHECK_L14_CHECK_T1_17taxa_2026-12-01.png` (277 KB)
- `RESULTS/FIGURE_by_coordinator/matrices_network_CHECK_L14_CHECK_T1_17taxa_2026-12-01/FIGURE_cluster_x_group_matrix_TRIM_CHECK_L14_CHECK_T1_17taxa_2026-12-01.pdf` (57 KB)
- `RESULTS/FIGURE_by_coordinator/matrices_network_CHECK_L14_CHECK_T1_17taxa_2026-12-01/FIGURE_cluster_x_group_matrix_TRIM_CHECK_L14_CHECK_T1_17taxa_2026-12-01.png` (262 KB)
- `RESULTS/FIGURE_by_coordinator/matrices_network_CHECK_L14_CHECK_T1_17taxa_2026-12-01/FIGURE_group_across_clusters_occupancy_CTL_CHECK_L14_CHECK_T1_17taxa_2026-12-01.pdf` (50 KB)
- `RESULTS/FIGURE_by_coordinator/matrices_network_CHECK_L14_CHECK_T1_17taxa_2026-12-01/FIGURE_group_across_clusters_occupancy_CTL_CHECK_L14_CHECK_T1_17taxa_2026-12-01.png` (141 KB)
- `RESULTS/FIGURE_by_coordinator/matrices_network_CHECK_L14_CHECK_T1_17taxa_2026-12-01/FIGURE_group_across_clusters_occupancy_TRIM_CHECK_L14_CHECK_T1_17taxa_2026-12-01.pdf` (52 KB)
- `RESULTS/FIGURE_by_coordinator/matrices_network_CHECK_L14_CHECK_T1_17taxa_2026-12-01/FIGURE_group_across_clusters_occupancy_TRIM_CHECK_L14_CHECK_T1_17taxa_2026-12-01.png` (148 KB)
- `RESULTS/FIGURE_by_coordinator/matrices_network_CHECK_L14_CHECK_T1_17taxa_2026-12-01/FIGURE_small_TRIM_pair_position_vs_group_CHECK_L14_CHECK_T1_17taxa_2026-12-01.pdf` (55 KB)
- `RESULTS/FIGURE_by_coordinator/matrices_network_CHECK_L14_CHECK_T1_17taxa_2026-12-01/FIGURE_small_TRIM_pair_position_vs_group_CHECK_L14_CHECK_T1_17taxa_2026-12-01.png` (270 KB)
- `RESULTS/FIGURE_by_coordinator/matrices_network_CHECK_L14_CHECK_T1_17taxa_2026-12-01/FIGURE_workflow_real_counts_CHECK_L14_CHECK_T1_17taxa_2026-12-01.pdf` (71 KB)
- `RESULTS/FIGURE_by_coordinator/matrices_network_CHECK_L14_CHECK_T1_17taxa_2026-12-01/FIGURE_workflow_real_counts_CHECK_L14_CHECK_T1_17taxa_2026-12-01.png` (226 KB)
- `RESULTS/FIGURE_by_coordinator/matrices_network_RECORD_L14_RECORD_T1_17taxa_gfc071_2026-12-01/EXTENDED_DATA_FIG_HOG_composed_RECORD_L14_RECORD_T1_17taxa_gfc071_2026-12-01.pdf` (1542 KB)
- `RESULTS/FIGURE_by_coordinator/matrices_network_RECORD_L14_RECORD_T1_17taxa_gfc071_2026-12-01/EXTENDED_DATA_FIG_HOG_composed_RECORD_L14_RECORD_T1_17taxa_gfc071_2026-12-01.png` (3520 KB)
- `RESULTS/FIGURE_by_coordinator/matrices_network_RECORD_L14_RECORD_T1_17taxa_gfc071_2026-12-01/EXTENDED_DATA_FIG_HOG_composed_RECORD_L14_RECORD_T1_17taxa_gfc071_2026-12-01_preview.png` (730 KB)
- `RESULTS/FIGURE_by_coordinator/matrices_network_RECORD_L14_RECORD_T1_17taxa_gfc071_2026-12-01/FIGURE_cluster_network_CTL_RECORD_L14_RECORD_T1_17taxa_gfc071_2026-12-01.pdf` (65 KB)
- `RESULTS/FIGURE_by_coordinator/matrices_network_RECORD_L14_RECORD_T1_17taxa_gfc071_2026-12-01/FIGURE_cluster_network_CTL_RECORD_L14_RECORD_T1_17taxa_gfc071_2026-12-01.png` (437 KB)
- `RESULTS/FIGURE_by_coordinator/matrices_network_RECORD_L14_RECORD_T1_17taxa_gfc071_2026-12-01/FIGURE_cluster_network_CTL_RECORD_L14_RECORD_T1_17taxa_gfc071_2026-12-01_labelled.pdf` (65 KB)
- `RESULTS/FIGURE_by_coordinator/matrices_network_RECORD_L14_RECORD_T1_17taxa_gfc071_2026-12-01/FIGURE_cluster_network_CTL_RECORD_L14_RECORD_T1_17taxa_gfc071_2026-12-01_labelled.png` (1013 KB)
- `RESULTS/FIGURE_by_coordinator/matrices_network_RECORD_L14_RECORD_T1_17taxa_gfc071_2026-12-01/FIGURE_cluster_network_TRIM_RECORD_L14_RECORD_T1_17taxa_gfc071_2026-12-01.pdf` (67 KB)
- `RESULTS/FIGURE_by_coordinator/matrices_network_RECORD_L14_RECORD_T1_17taxa_gfc071_2026-12-01/FIGURE_cluster_network_TRIM_RECORD_L14_RECORD_T1_17taxa_gfc071_2026-12-01.png` (394 KB)
- `RESULTS/FIGURE_by_coordinator/matrices_network_RECORD_L14_RECORD_T1_17taxa_gfc071_2026-12-01/FIGURE_cluster_network_TRIM_RECORD_L14_RECORD_T1_17taxa_gfc071_2026-12-01_labelled.pdf` (67 KB)
- `RESULTS/FIGURE_by_coordinator/matrices_network_RECORD_L14_RECORD_T1_17taxa_gfc071_2026-12-01/FIGURE_cluster_network_TRIM_RECORD_L14_RECORD_T1_17taxa_gfc071_2026-12-01_labelled.png` (894 KB)
- `RESULTS/FIGURE_by_coordinator/matrices_network_RECORD_L14_RECORD_T1_17taxa_gfc071_2026-12-01/FIGURE_cluster_x_OG_beside_group_CTL_RECORD_L14_RECORD_T1_17taxa_gfc071_2026-12-01.pdf` (58 KB)
- `RESULTS/FIGURE_by_coordinator/matrices_network_RECORD_L14_RECORD_T1_17taxa_gfc071_2026-12-01/FIGURE_cluster_x_OG_beside_group_CTL_RECORD_L14_RECORD_T1_17taxa_gfc071_2026-12-01.png` (268 KB)
- `RESULTS/FIGURE_by_coordinator/matrices_network_RECORD_L14_RECORD_T1_17taxa_gfc071_2026-12-01/FIGURE_cluster_x_OG_beside_group_CTL_RECORD_L14_RECORD_T1_17taxa_gfc071_2026-12-01_labelled.pdf` (68 KB)
- `RESULTS/FIGURE_by_coordinator/matrices_network_RECORD_L14_RECORD_T1_17taxa_gfc071_2026-12-01/FIGURE_cluster_x_OG_beside_group_CTL_RECORD_L14_RECORD_T1_17taxa_gfc071_2026-12-01_labelled.png` (1299 KB)
- `RESULTS/FIGURE_by_coordinator/matrices_network_RECORD_L14_RECORD_T1_17taxa_gfc071_2026-12-01/FIGURE_cluster_x_OG_beside_group_TRIM_RECORD_L14_RECORD_T1_17taxa_gfc071_2026-12-01.pdf` (60 KB)
- `RESULTS/FIGURE_by_coordinator/matrices_network_RECORD_L14_RECORD_T1_17taxa_gfc071_2026-12-01/FIGURE_cluster_x_OG_beside_group_TRIM_RECORD_L14_RECORD_T1_17taxa_gfc071_2026-12-01.png` (255 KB)
- `RESULTS/FIGURE_by_coordinator/matrices_network_RECORD_L14_RECORD_T1_17taxa_gfc071_2026-12-01/FIGURE_cluster_x_OG_beside_group_TRIM_RECORD_L14_RECORD_T1_17taxa_gfc071_2026-12-01_labelled.pdf` (69 KB)
- `RESULTS/FIGURE_by_coordinator/matrices_network_RECORD_L14_RECORD_T1_17taxa_gfc071_2026-12-01/FIGURE_cluster_x_OG_beside_group_TRIM_RECORD_L14_RECORD_T1_17taxa_gfc071_2026-12-01_labelled.png` (1300 KB)
- `RESULTS/FIGURE_by_coordinator/matrices_network_RECORD_L14_RECORD_T1_17taxa_gfc071_2026-12-01/FIGURE_cluster_x_group_matrix_CTL_RECORD_L14_RECORD_T1_17taxa_gfc071_2026-12-01.pdf` (55 KB)
- `RESULTS/FIGURE_by_coordinator/matrices_network_RECORD_L14_RECORD_T1_17taxa_gfc071_2026-12-01/FIGURE_cluster_x_group_matrix_CTL_RECORD_L14_RECORD_T1_17taxa_gfc071_2026-12-01.png` (276 KB)
- `RESULTS/FIGURE_by_coordinator/matrices_network_RECORD_L14_RECORD_T1_17taxa_gfc071_2026-12-01/FIGURE_cluster_x_group_matrix_CTL_RECORD_L14_RECORD_T1_17taxa_gfc071_2026-12-01_labelled.pdf` (63 KB)
- `RESULTS/FIGURE_by_coordinator/matrices_network_RECORD_L14_RECORD_T1_17taxa_gfc071_2026-12-01/FIGURE_cluster_x_group_matrix_CTL_RECORD_L14_RECORD_T1_17taxa_gfc071_2026-12-01_labelled.png` (1065 KB)
- `RESULTS/FIGURE_by_coordinator/matrices_network_RECORD_L14_RECORD_T1_17taxa_gfc071_2026-12-01/FIGURE_cluster_x_group_matrix_TRIM_RECORD_L14_RECORD_T1_17taxa_gfc071_2026-12-01.pdf` (57 KB)
- `RESULTS/FIGURE_by_coordinator/matrices_network_RECORD_L14_RECORD_T1_17taxa_gfc071_2026-12-01/FIGURE_cluster_x_group_matrix_TRIM_RECORD_L14_RECORD_T1_17taxa_gfc071_2026-12-01.png` (260 KB)
- `RESULTS/FIGURE_by_coordinator/matrices_network_RECORD_L14_RECORD_T1_17taxa_gfc071_2026-12-01/FIGURE_cluster_x_group_matrix_TRIM_RECORD_L14_RECORD_T1_17taxa_gfc071_2026-12-01_labelled.pdf` (64 KB)
- `RESULTS/FIGURE_by_coordinator/matrices_network_RECORD_L14_RECORD_T1_17taxa_gfc071_2026-12-01/FIGURE_cluster_x_group_matrix_TRIM_RECORD_L14_RECORD_T1_17taxa_gfc071_2026-12-01_labelled.png` (1035 KB)
- `RESULTS/FIGURE_by_coordinator/matrices_network_RECORD_L14_RECORD_T1_17taxa_gfc071_2026-12-01/FIGURE_group_across_clusters_occupancy_CTL_RECORD_L14_RECORD_T1_17taxa_gfc071_2026-12-01.pdf` (49 KB)
- `RESULTS/FIGURE_by_coordinator/matrices_network_RECORD_L14_RECORD_T1_17taxa_gfc071_2026-12-01/FIGURE_group_across_clusters_occupancy_CTL_RECORD_L14_RECORD_T1_17taxa_gfc071_2026-12-01.png` (145 KB)
- `RESULTS/FIGURE_by_coordinator/matrices_network_RECORD_L14_RECORD_T1_17taxa_gfc071_2026-12-01/FIGURE_group_across_clusters_occupancy_CTL_RECORD_L14_RECORD_T1_17taxa_gfc071_2026-12-01_labelled.pdf` (50 KB)
- `RESULTS/FIGURE_by_coordinator/matrices_network_RECORD_L14_RECORD_T1_17taxa_gfc071_2026-12-01/FIGURE_group_across_clusters_occupancy_CTL_RECORD_L14_RECORD_T1_17taxa_gfc071_2026-12-01_labelled.png` (386 KB)
- `RESULTS/FIGURE_by_coordinator/matrices_network_RECORD_L14_RECORD_T1_17taxa_gfc071_2026-12-01/FIGURE_group_across_clusters_occupancy_TRIM_RECORD_L14_RECORD_T1_17taxa_gfc071_2026-12-01.pdf` (51 KB)
- `RESULTS/FIGURE_by_coordinator/matrices_network_RECORD_L14_RECORD_T1_17taxa_gfc071_2026-12-01/FIGURE_group_across_clusters_occupancy_TRIM_RECORD_L14_RECORD_T1_17taxa_gfc071_2026-12-01.png` (149 KB)
- `RESULTS/FIGURE_by_coordinator/matrices_network_RECORD_L14_RECORD_T1_17taxa_gfc071_2026-12-01/FIGURE_group_across_clusters_occupancy_TRIM_RECORD_L14_RECORD_T1_17taxa_gfc071_2026-12-01_labelled.pdf` (53 KB)
- `RESULTS/FIGURE_by_coordinator/matrices_network_RECORD_L14_RECORD_T1_17taxa_gfc071_2026-12-01/FIGURE_group_across_clusters_occupancy_TRIM_RECORD_L14_RECORD_T1_17taxa_gfc071_2026-12-01_labelled.png` (395 KB)
- `RESULTS/FIGURE_by_coordinator/matrices_network_RECORD_L14_RECORD_T1_17taxa_gfc071_2026-12-01/FIGURE_layers_orthogroup_to_tree_group_CTL_RECORD_L14_RECORD_T1_17taxa_gfc071_2026-12-01.pdf` (66 KB)
- `RESULTS/FIGURE_by_coordinator/matrices_network_RECORD_L14_RECORD_T1_17taxa_gfc071_2026-12-01/FIGURE_layers_orthogroup_to_tree_group_CTL_RECORD_L14_RECORD_T1_17taxa_gfc071_2026-12-01.png` (3034 KB)
- `RESULTS/FIGURE_by_coordinator/matrices_network_RECORD_L14_RECORD_T1_17taxa_gfc071_2026-12-01/FIGURE_layers_orthogroup_to_tree_group_CTL_RECORD_L14_RECORD_T1_17taxa_gfc071_2026-12-01_corrected_2026-12-02.pdf` (67 KB)
- `RESULTS/FIGURE_by_coordinator/matrices_network_RECORD_L14_RECORD_T1_17taxa_gfc071_2026-12-01/FIGURE_layers_orthogroup_to_tree_group_CTL_RECORD_L14_RECORD_T1_17taxa_gfc071_2026-12-01_corrected_2026-12-02.png` (1940 KB)
- `RESULTS/FIGURE_by_coordinator/matrices_network_RECORD_L14_RECORD_T1_17taxa_gfc071_2026-12-01/FIGURE_layers_orthogroup_to_tree_group_TRIM_RECORD_L14_RECORD_T1_17taxa_gfc071_2026-12-01.pdf` (67 KB)
- `RESULTS/FIGURE_by_coordinator/matrices_network_RECORD_L14_RECORD_T1_17taxa_gfc071_2026-12-01/FIGURE_layers_orthogroup_to_tree_group_TRIM_RECORD_L14_RECORD_T1_17taxa_gfc071_2026-12-01.png` (2417 KB)
- `RESULTS/FIGURE_by_coordinator/matrices_network_RECORD_L14_RECORD_T1_17taxa_gfc071_2026-12-01/FIGURE_layers_orthogroup_to_tree_group_TRIM_RECORD_L14_RECORD_T1_17taxa_gfc071_2026-12-01_corrected_2026-12-02.pdf` (68 KB)
- `RESULTS/FIGURE_by_coordinator/matrices_network_RECORD_L14_RECORD_T1_17taxa_gfc071_2026-12-01/FIGURE_layers_orthogroup_to_tree_group_TRIM_RECORD_L14_RECORD_T1_17taxa_gfc071_2026-12-01_corrected_2026-12-02.png` (1535 KB)
- `RESULTS/FIGURE_by_coordinator/matrices_network_RECORD_L14_RECORD_T1_17taxa_gfc071_2026-12-01/FIGURE_small_TRIM_pair_position_vs_group_RECORD_L14_RECORD_T1_17taxa_gfc071_2026-12-01.pdf` (54 KB)
- `RESULTS/FIGURE_by_coordinator/matrices_network_RECORD_L14_RECORD_T1_17taxa_gfc071_2026-12-01/FIGURE_small_TRIM_pair_position_vs_group_RECORD_L14_RECORD_T1_17taxa_gfc071_2026-12-01.png` (1037 KB)
- `RESULTS/FIGURE_by_coordinator/matrices_network_RECORD_L14_RECORD_T1_17taxa_gfc071_2026-12-01/FIGURE_workflow_real_counts_RECORD_L14_RECORD_T1_17taxa_gfc071_2026-12-01.pdf` (70 KB)
- `RESULTS/FIGURE_by_coordinator/matrices_network_RECORD_L14_RECORD_T1_17taxa_gfc071_2026-12-01/FIGURE_workflow_real_counts_RECORD_L14_RECORD_T1_17taxa_gfc071_2026-12-01.png` (874 KB)
- `RESULTS/FIGURE_by_coordinator/matrices_network_RECORD_L14_RECORD_T1_17taxa_gfc071_2026-12-01/hires_2026-12-02/FIGURE_cluster_network_CTL_RECORD_L14_RECORD_T1_17taxa_gfc071_2026-12-01.png` (1013 KB)
- `RESULTS/FIGURE_by_coordinator/matrices_network_RECORD_L14_RECORD_T1_17taxa_gfc071_2026-12-01/hires_2026-12-02/FIGURE_cluster_network_TRIM_RECORD_L14_RECORD_T1_17taxa_gfc071_2026-12-01.png` (894 KB)
- `RESULTS/FIGURE_by_coordinator/matrices_network_RECORD_L14_RECORD_T1_17taxa_gfc071_2026-12-01/hires_2026-12-02/FIGURE_cluster_x_OG_beside_group_CTL_RECORD_L14_RECORD_T1_17taxa_gfc071_2026-12-01.png` (625 KB)
- `RESULTS/FIGURE_by_coordinator/matrices_network_RECORD_L14_RECORD_T1_17taxa_gfc071_2026-12-01/hires_2026-12-02/FIGURE_cluster_x_OG_beside_group_TRIM_RECORD_L14_RECORD_T1_17taxa_gfc071_2026-12-01.png` (591 KB)
- `RESULTS/FIGURE_by_coordinator/matrices_network_RECORD_L14_RECORD_T1_17taxa_gfc071_2026-12-01/hires_2026-12-02/FIGURE_cluster_x_group_matrix_CTL_RECORD_L14_RECORD_T1_17taxa_gfc071_2026-12-01.png` (640 KB)
- `RESULTS/FIGURE_by_coordinator/matrices_network_RECORD_L14_RECORD_T1_17taxa_gfc071_2026-12-01/hires_2026-12-02/FIGURE_cluster_x_group_matrix_TRIM_RECORD_L14_RECORD_T1_17taxa_gfc071_2026-12-01.png` (604 KB)
- `RESULTS/FIGURE_by_coordinator/matrices_network_RECORD_L14_RECORD_T1_17taxa_gfc071_2026-12-01/hires_2026-12-02/FIGURE_group_across_clusters_occupancy_CTL_RECORD_L14_RECORD_T1_17taxa_gfc071_2026-12-01.png` (341 KB)
- `RESULTS/FIGURE_by_coordinator/matrices_network_RECORD_L14_RECORD_T1_17taxa_gfc071_2026-12-01/hires_2026-12-02/FIGURE_group_across_clusters_occupancy_TRIM_RECORD_L14_RECORD_T1_17taxa_gfc071_2026-12-01.png` (351 KB)

## L28: `L28_duplication_age_bracketed`

| copied file | KB |
|---|---|
| [`RESULTS/L28_B4_group_assignment_planted_control_2026-11-30.tsv`](L28_duplication_age_bracketed/RESULTS/L28_B4_group_assignment_planted_control_2026-11-30.tsv) | 7 |
| [`RESULTS/L28_control_NEG_2026-11-30_TEST.tsv`](L28_duplication_age_bracketed/RESULTS/L28_control_NEG_2026-11-30_TEST.tsv) | 13 |
| [`RESULTS/L28_control_NEG_2026-12-01.tsv`](L28_duplication_age_bracketed/RESULTS/L28_control_NEG_2026-12-01.tsv) | 13 |
| [`RESULTS/L28_control_POS_cells_2026-11-30.tsv`](L28_duplication_age_bracketed/RESULTS/L28_control_POS_cells_2026-11-30.tsv) | 6 |
| [`RESULTS/REPORT_duplication_age_bracketed_2026-11-30.txt`](L28_duplication_age_bracketed/RESULTS/REPORT_duplication_age_bracketed_2026-11-30.txt) | 10 |

Figures (not copied; lane path under `F:\data\_WL_GFC_SD_closure_2026-11-29\L28_duplication_age_bracketed\`):

- `RESULTS/L28_FIG_duplication_landscape_2026-11-30_TEST_LA.pdf` (251 KB)
- `RESULTS/L28_FIG_duplication_landscape_2026-11-30_TEST_LA.png` (1148 KB)
- `RESULTS/L28_FIG_duplication_landscape_2026-11-30_TEST_strict.pdf` (311 KB)
- `RESULTS/L28_FIG_duplication_landscape_2026-11-30_TEST_strict.png` (1119 KB)
- `RESULTS/L28_FIG_duplication_landscape_2026-12-01_LA.pdf` (251 KB)
- `RESULTS/L28_FIG_duplication_landscape_2026-12-01_LA.png` (1131 KB)
- `RESULTS/L28_FIG_duplication_landscape_2026-12-01_LA_v2fix_2026-12-02.pdf` (250 KB)
- `RESULTS/L28_FIG_duplication_landscape_2026-12-01_LA_v2fix_2026-12-02.png` (3270 KB)

## L18: `L18_hog_network_figures`

| copied file | KB |
|---|---|
| [`RESULTS/REPORT_hog_network_figures_2026-11-30.txt`](L18_hog_network_figures/RESULTS/REPORT_hog_network_figures_2026-11-30.txt) | 14 |

Figures (not copied; lane path under `F:\data\_WL_GFC_SD_closure_2026-11-29\L18_hog_network_figures\`):

- `RESULTS/CTL_fig1_og_network_p1_2026-11-30.pdf` (153 KB)
- `RESULTS/CTL_fig1_og_network_p1_2026-11-30.png` (8537 KB)
- `RESULTS/CTL_fig1_og_network_p2_matrix_2026-11-30.pdf` (29 KB)
- `RESULTS/CTL_fig1_og_network_p2_matrix_2026-11-30.png` (584 KB)
- `RESULTS/CTL_fig2_seq_network_p01_matrix_family_2026-11-30.pdf` (42 KB)
- `RESULTS/CTL_fig2_seq_network_p01_matrix_family_2026-11-30.png` (564 KB)
- `RESULTS/CTL_fig2_seq_network_p02_matrix_CTL_S01_2026-11-30.pdf` (40 KB)
- `RESULTS/CTL_fig2_seq_network_p02_matrix_CTL_S01_2026-11-30.png` (475 KB)
- `RESULTS/CTL_fig2_seq_network_p03_matrix_CTL_S02_2026-11-30.pdf` (33 KB)
- `RESULTS/CTL_fig2_seq_network_p03_matrix_CTL_S02_2026-11-30.png` (396 KB)
- `RESULTS/CTL_fig2_seq_network_p04_matrix_CTL_S04_2026-11-30.pdf` (33 KB)
- `RESULTS/CTL_fig2_seq_network_p04_matrix_CTL_S04_2026-11-30.png` (404 KB)
- `RESULTS/CTL_fig2_seq_network_p05_matrix_CTL_S05_2026-11-30.pdf` (33 KB)
- `RESULTS/CTL_fig2_seq_network_p05_matrix_CTL_S05_2026-11-30.png` (406 KB)
- `RESULTS/CTL_fig2_seq_network_p06_nodelink_2026-11-30.pdf` (80 KB)
- `RESULTS/CTL_fig2_seq_network_p06_nodelink_2026-11-30.png` (3069 KB)
- `RESULTS/CTL_fig2_seq_network_p07_nodelink_2026-11-30.pdf` (93 KB)
- `RESULTS/CTL_fig2_seq_network_p07_nodelink_2026-11-30.png` (3384 KB)
- `RESULTS/CTL_fig2_seq_network_p08_nodelink_2026-11-30.pdf` (66 KB)
- `RESULTS/CTL_fig2_seq_network_p08_nodelink_2026-11-30.png` (2829 KB)
- `RESULTS/CTL_fig2_seq_network_p09_nodelink_2026-11-30.pdf` (64 KB)
- `RESULTS/CTL_fig2_seq_network_p09_nodelink_2026-11-30.png` (2806 KB)
- `RESULTS/CTL_fig2_seq_network_p10_nodelink_2026-11-30.pdf` (57 KB)
- `RESULTS/CTL_fig2_seq_network_p10_nodelink_2026-11-30.png` (3123 KB)
- `RESULTS/CTL_fig3_layer_comparison_2026-11-30.pdf` (48 KB)
- `RESULTS/CTL_fig3_layer_comparison_2026-11-30.png` (1304 KB)
- `RESULTS/CTL_fig4_method_schematic_2026-11-30.pdf` (36 KB)
- `RESULTS/CTL_fig4_method_schematic_2026-11-30.png` (770 KB)
- `RESULTS/GALLERY_hog_network_CTL_2026-11-30.pdf` (430 KB)
- `RESULTS/GALLERY_hog_network_TRIM_2026-11-30.pdf` (358 KB)
- `RESULTS/TRIM_fig1_og_network_p1_2026-11-30.pdf` (170 KB)
- `RESULTS/TRIM_fig1_og_network_p1_2026-11-30.png` (9424 KB)
- `RESULTS/TRIM_fig1_og_network_p2_matrix_2026-11-30.pdf` (29 KB)
- `RESULTS/TRIM_fig1_og_network_p2_matrix_2026-11-30.png` (596 KB)
- `RESULTS/TRIM_fig2_seq_network_p01_matrix_family_2026-11-30.pdf` (44 KB)
- `RESULTS/TRIM_fig2_seq_network_p01_matrix_family_2026-11-30.png` (579 KB)
- `RESULTS/TRIM_fig2_seq_network_p02_matrix_TRIM_S01_2026-11-30.pdf` (43 KB)
- `RESULTS/TRIM_fig2_seq_network_p02_matrix_TRIM_S01_2026-11-30.png` (526 KB)
- `RESULTS/TRIM_fig2_seq_network_p03_matrix_TRIM_S02_2026-11-30.pdf` (35 KB)
- `RESULTS/TRIM_fig2_seq_network_p03_matrix_TRIM_S02_2026-11-30.png` (413 KB)
- `RESULTS/TRIM_fig2_seq_network_p04_matrix_TRIM_S03_2026-11-30.pdf` (34 KB)
- `RESULTS/TRIM_fig2_seq_network_p04_matrix_TRIM_S03_2026-11-30.png` (412 KB)
- `RESULTS/TRIM_fig2_seq_network_p05_matrix_TRIM_S04_2026-11-30.pdf` (35 KB)
- `RESULTS/TRIM_fig2_seq_network_p05_matrix_TRIM_S04_2026-11-30.png` (445 KB)
- `RESULTS/TRIM_fig2_seq_network_p06_nodelink_2026-11-30.pdf` (89 KB)
- `RESULTS/TRIM_fig2_seq_network_p06_nodelink_2026-11-30.png` (3137 KB)
- `RESULTS/TRIM_fig2_seq_network_p07_nodelink_2026-11-30.pdf` (61 KB)
- `RESULTS/TRIM_fig2_seq_network_p07_nodelink_2026-11-30.png` (3000 KB)
- `RESULTS/TRIM_fig2_seq_network_p08_nodelink_2026-11-30.pdf` (49 KB)
- `RESULTS/TRIM_fig2_seq_network_p08_nodelink_2026-11-30.png` (1338 KB)
- `RESULTS/TRIM_fig3_layer_comparison_2026-11-30.pdf` (44 KB)
- `RESULTS/TRIM_fig3_layer_comparison_2026-11-30.png` (1400 KB)
- `RESULTS/TRIM_fig4_method_schematic_2026-11-30.pdf` (36 KB)
- `RESULTS/TRIM_fig4_method_schematic_2026-11-30.png` (784 KB)
