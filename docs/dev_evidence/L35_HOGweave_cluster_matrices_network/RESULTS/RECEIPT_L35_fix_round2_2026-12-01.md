# RECEIPT L35 fix round 2 (2026-12-01): hogweave 0.1.1 after the second verifier

Lane L35 (HOGweave cluster matrices, network of clusters, GFC-09), worklane WL12. One bounded fix round on the findings of
`verifier2\REPORT_L35_verifier_second_pass_2026-12-01.txt`. Run of record: B4 folder `L14_RECORD_T1_17taxa_gfc071_2026-12-01` (L08, read only).
Unless said otherwise: view inclusive, gap 500 kb, >= 3 members, stage recovered, groups at N12.

**No count of the record moved.** T = M + U + D + R, matrix columns, matched components and species-only classes under the lane rule are identical before and after
(the table bodies of locus_membership, cluster_correspondence, cluster_composition_long, group_locus_occupancy, locus_group_discordance and of the 16 wide matrices per
family are byte-identical once the header lines are left out). The round changes what the outputs say about themselves, adds columns and tables, and closes three latent cases.

## 1. What was done, per fix
| fix | finding | what the outputs now do | test (tests\test_fixround2.py) |
|---|---|---|---|
| 1 | W06 | `cluster_network_edges` (and the json): composition_HOG edges name the shared groups with their kind (`shared_groups`, residual written "id (residual)") and carry `edge_class` (shared group / shared residual group only / mixed), `n_shared_residual`, `n_shared_not_residual`, `n_shared_unknown_kind`, `shared_residual_groups`; the `state` text of a residual-only edge says it is not one shared ancestral gene. New table `network_edge_classes_<FAM>`; nodes gain `residual_groups_HOG`. The edge type is unchanged. | W06_NetworkEdgeClass (2) |
| 2 | W08 | `record_gate` rule 5: refuses a folder whose run info records another run name or an intended label other than RECORD, and a folder whose run info is byte-identical to that of a test / check folder (renamed copy). L08 was not edited: its run info has neither field, so every RECORD header states the gap {missing provenance field}. | W08_RecordGate (4, one REAL) |
| 3 | W10 | `ACCEPTANCE_<FAM>` has the column `check_kind`; totals are printed per kind (header, run log, `ACCEPTANCE_by_check_kind_<FAM>`, json), never as one PASS count. New external known-answer checks: two for C-type lectin, four planted fixtures (T = M + U + D + R, GFC-09, species-only classes, network). | W10_CheckKinds (2; one shows that three wrong rules fail the planted checks) |
| 4 | W12 | Legacy GFC-09 headers: overlap of family units with distinct-gene totals beside row totals; records searched only inside the largest cluster (M or R, never D); label of the pilot run read from the pilot tables; one sign convention (Gar minus Mac) in every header of the lane, with the Gar minus Mac columns added beside the first-round columns. | W12_Headers (3, one REAL) |
| 5 | W14 | `NEG_occupancy_label_shuffle_<FAM>`: `P_resolution`, `reading_PROPOSAL`, `statement`; the statement of THIS run is a header line of both occupancy tables and a line of the run log. The CTL number of the fix-round-1 receipt (P 0.015, a check-run number) is corrected there. | W14_OccupancyStatement (2) |
| 6 | W07 / W03 / W11 | A grouped copy with an empty group kind counts as a candidate and is set apart in the occupancy shuffle (planted case P6); `gfc09.decompose` raises on a state outside the declared states. No such copy exists on the record: no number moves. | W07_W03_W11_Latent (3) |
| 7 | list 1-8 | Species-only tables: per group, whether the only candidates are copies without an orthogroup, and the class under the narrower definition (same-orthogroup candidates only); table `species_only_tally_two_candidate_definitions_<FAM>`. GFC-09: M, R and the pattern flags with and without the neighbour window, side by side (`*_W32_evidence_only` columns; table `GFC09_M_R_flags_by_evidence_set_<FAM>`; pilot rows of the stacked-bar table). | Provisional_ReadsAsSupported (4) |

## 2. Before / after (before = hogweave 0.1.0, kept; after = hogweave 0.1.1 rerun)
Full table, 73 rows: `RESULTS\BEFORE_AFTER_fix_round2_2026-12-01.tsv` (made by `code\compare_before_after_fix2.py`; 30 rows unchanged, 43 changed or new).

### 2a. Numbers of record: unchanged
| quantity | TRIM | C-type lectin |
|---|---|---|
| T = M + U + D + R, recovered | Gar 302 = 231 + 0 + 61 + 10; Mac 270 = 204 + 0 + 53 + 13 | Gar 364 = 206 + 0 + 118 + 40; Mac 351 = 215 + 0 + 98 + 38 |
| T = M + U + D + R, annotated | Gar 248 = 187 + 0 + 59 + 2; Mac 226 = 164 + 0 + 52 + 10 | Gar 288 = 146 + 0 + 110 + 32; Mac 253 = 136 + 0 + 90 + 27 |
| group columns / orthogroup columns | 99 (22 residual) / 94 | 90 (26 residual) / 112 |
| matched components | 15 (13 of 1 : 1, one 2 : 1, one 2 : 2) | 16 (all 1 : 1) |
| species-only groups, lane rule, not residual (with candidate / unknown) | Gar 23 / 5; Mac 8 / 3 | Gar 16 / 6; Mac 5 / 1 |
| species-only groups, residual | Gar 3 with candidate + 1 unknown; Mac 1 with candidate | Gar 2 with candidate + 1 unknown; Mac 1 unknown |
| network edges by type | 61 positional, 35 composition_HOG, 117 composition_OG, 7 uncertain | 28, 27, 738, 5 |
| occupancy shuffle | 0 of 12; median 5 (3-7); P_low 0.005 | 0 of 15; median 1 (0-3); P_low 0.2139 |
| M either / W32 only; R reported / W32 only | Gar 231 / 223, 10 / 18; Mac 204 / 197, 13 / 20 | Gar 206 / 131, 40 / 115; Mac 215 / 145, 38 / 108 |
| GFC-09 family row, recovered (Gar minus Mac) | dT 32 = 27 + 0 + 8 - 3; flag: within matched | dT 13 = -9 + 0 + 20 + 2; flags: outside matched; opposing |
| GFC-09 legacy | 126 units; rows Gar 3,856 / Mac 3,662; flags 32 / 7 / 4 / 7, none 77 | |

### 2b. Numbers and wordings that changed or are new
| what | before | after | cause |
|---|---|---|---|
| TRIM composition_HOG edges, by class | 35 edges, no class, `shared_groups` empty | 10 shared group + 17 shared residual group only + 8 mixed; groups named in 35 of 35 | {definition}: residual groups marked (W06) |
| CTL composition_HOG edges, by class | 27 edges, no class | 10 shared group + 9 shared residual group only + 8 mixed (conservative views: 10 + 10 + 7) | {definition} (W06) |
| Acceptance, TRIM | 163 PASS + 1 INFO, one count | 171 PASS + 1 INFO: by construction 48; two counts of the same data 76; partition invariant 40; external known answer 7 PASS + 1 INFO | {definition}: kinds stated; 4 O7 checks + 4 planted fixtures added (W10) |
| Acceptance, CTL | 160 PASS, one count | 170 PASS: 48; 76; 40; external known answer 6 (was 0) | {definition}: 4 O7 checks + 2 earlier-lane answers + 4 planted fixtures added (W10) |
| Acceptance, both families | "323 PASS" | by construction 96; two counts of the same data 152; partition invariant 80; external known answer 13 PASS + 1 INFO (5 earlier-lane answers + 4 planted fixtures counted in each family table = 9 distinct checks) | {definition} (W10). The verifier's tally of the before state, 96 / 144 / 80 / 3, is reproduced by the kinds: 152 = 144 + 8 new O7 rows |
| CTL external answer 1 | none | L22 region CTL_P01 copy by copy: Gar 102 in the view, 102 plotted by L22, 101 in both; Mac 109, 110, 109; every difference has a recorded cause: PASS | L22 count 110 vs view 109 (Mac) = one copy on an excluded assembly interval {definition}; Gar 102 = 102 is one copy out (excluded interval) and one in (row of the B4 table that the L22 catalogue file lacks {data version}), not identity |
| CTL external answer 2 | none | largest cluster locus per haplotype contains the largest W32 cluster of GFC003 (Gar LG20:17.52-22.73 Mb, 64 label copies; Mac LG11:16.63-21.39 Mb, 61) and holds 74 / 74 annotated copies: PASS | {definition}: new check |
| Occupancy reading, TRIM | number only | "fewer rows than the label shuffle"; P_low 0.005 at resolution 1 / 201 | {definition}: reading printed with the shuffle of the same run (W14) |
| Occupancy reading, CTL | fix-round-1 receipt: median 2, P_low 0.015 | "the observation does not differ from the label shuffle" (median 1, P_low 0.21): the statement is not informative for C-type lectin | {data version: groups of the record}: 0.015 was a CHECK-run number (W14) |
| Species-only groups under the narrower definition (same-orthogroup candidates only), not residual | not written | TRIM Gar 18 with candidate / 5 no candidate / 5 unknown; Mac 6 / 2 / 3. CTL Gar 14 / 2 / 6; Mac 4 / 1 / 1. Residual groups: unchanged | {definition}: second tally beside the lane rule (W05). The 10 groups without a same-orthogroup candidate (5 + 2 + 2 + 1) are the verifier's "10 of 58" |
| Groups whose ONLY candidates are copies without an orthogroup (column `only_candidates_lack_an_orthogroup_counterpart_loci`) | not written | 3 (all TRIM, seen only in Gar); whole-haplotype scope: 1 | {definition}: the column counts every candidate type of the lane rule. The verifier's 10 = 3 with copies without an orthogroup only + 7 that also face pending / not-in-a-tree copies of another orthogroup (the lane's fourth candidate type) |
| CTL GFC-09 family row under W32 evidence only, recovered | not written; flags not recomputed | M 131 / 145, R 115 / 108, dM -14, dO +27; flag: opposing only (the flag "outside matched" is lost: 27 / 41 = 0.66 < 2 / 3) | {definition}: same row without the neighbour window (W13) |
| CTL GFC-09 family row under W32 evidence only, annotated | not written | M 98 / 96, R 80 / 67, dM +2, dO +33; flag: outside matched (unchanged) | {definition} (W13) |
| TRIM GFC-09 family row under W32 evidence only | not written | recovered M 223 / 197, R 18 / 20, dM +26, dO +6; annotated M 180 / 158, R 9 / 16, dM +22, dO 0; flag: within matched (unchanged) | {definition} (W13) |
| Sign convention in the pilot headers | O6 tables: Mac minus Gar; GFC09 tables: both | one line in every header: Gar minus Mac; O6 tables keep dT ... dO (Mac minus Gar, named so in their header) and gain dT_Gar_minus_Mac ... dO_Gar_minus_Mac | {execution version} (W12c) |
| Legacy GFC-09 header, overlap | absent | 394 Gar / 369 Mac annotated genes in more than one family unit; 3,856 / 3,662 gene x unit rows; 3,448 / 3,284 distinct genes; "never sum units as genes" | {definition} (W12a) |
| Legacy GFC-09 header, records | absent | pseudogene records Gar 120 M / 7 R / 0 D, Mac 85 / 31 / 0; unannotated candidates Gar 116 / 13 / 0, Mac 277 / 97 / 0: searched only inside the largest cluster, D = 0 by construction | {definition} (W12b) |
| Legacy GFC-09 header, pilot label | "(CHECK = not the run of record)" on the record run | "(RECORD = groups of the B4 run of record)", read from the pilot tables | {execution version}: static text removed (W12d) |
| RECORD headers | no provenance line | one line: what the label rests on, with {missing provenance field} | {missing provenance field} (W08) |
| Version in every header | hogweave 0.1.0 | hogweave 0.1.1 | {execution version} |
| Imported L08 code (header line "pins", 12 files) | code as it was before the L58 edits: `gfcgraph\__init__.py` c9ef4cb3228b, `validation\b2_family_repertoire.py` 4738955afe9e (version not logged by that run) | code that reports gfcgraph 0.7.2 (run log): d500fe9a7f51 and 10f956d50211; the other 10 pinned files unchanged | {execution version}: lane L58 (family as a parameter) edited the L08 code at 09:41-09:53, between the two runs; NOT a change of this round. No table body moved (section 2a), so the 0.7.2 code gives the same loci, components and counts on TRIM and C-type lectin |
| Files per run | 96 | 104 (+ 4 new tables per family) | new tables, section 4 |

Distinct-gene totals of the legacy universe by category (new table `GFC09_legacy_totals_rows_and_distinct_genes_2026-12-01.tsv`): 245 Gar / 182 Mac annotated genes
have more than one category across units, so the category totals of distinct genes are not a partition (M 2,221 / 2,037; D 979 / 965; R 494 / 465).

## 3. Tests
Suite run ONCE, file by file, each with >= 1 GB free: **86 tests, all pass, 175.3 s** (wall time, sum of four processes; unittest time 133.4 s):
test_core 26 (4.1 s), test_fixround2 20 new (24.8 s), test_fixround 28 (45.3 s), test_integration 12 (101.1 s). Output: `RESULTS\test_output_fix_round2_2026-12-01.txt`.
Two old tests start `run_hogweave.py` as a child process for a refusal (a few seconds each): for that moment two python processes of this lane exist.

## 4. Columns and tables added; nothing renamed, nothing removed
The coordinator's figure scripts (`code\fig_*_coordinator.py`) were not edited and not run. **No column they read was renamed.** They filter
`edge_type == "composition_HOG"`: that value is unchanged (the class is a new column, not a new edge type).
- `cluster_network_edges`: edge_class, n_shared_residual, n_shared_not_residual, n_shared_unknown_kind, shared_residual_groups; `shared_groups` is now filled for composition edges; `state` text changed for composition_HOG edges.
- `cluster_network_nodes`: n_residual_groups_HOG, residual_groups_HOG. `cluster_components_summary`: 3 new rows per view (what = "composition_HOG ('shared tree group') edges by class ...").
- `ACCEPTANCE`: check_kind (third column). `NEG_occupancy_label_shuffle`: P_resolution, reading_PROPOSAL, statement.
- `spatial_decomposition`, `spatial_decomposition_by_component_set`: dT_Gar_minus_Mac, dM_Gar_minus_Mac, dU_Gar_minus_Mac, dD_Gar_minus_Mac, dR_Gar_minus_Mac, dO_Gar_minus_Mac, sign_of_dT_dM_dU_dD_dR_dO.
- `shared_private_comparison`, `group_repertoire_classes`, `species_only_groups`: delta_Gar_minus_Mac; the last two also species_only_class_same_OG_candidates_only, species_only_class_same_OG_candidates_only_counterpart_loci, only_candidates_lack_an_orthogroup, only_candidates_lack_an_orthogroup_counterpart_loci, n_same_OG_candidates_at_counterpart_loci, n_same_OG_candidates_in_other_hap.
- `GFC09_spatial_decomposition`: Gar_M_W32_evidence_only, Gar_R_W32_evidence_only, Mac_M_W32_evidence_only, Mac_R_W32_evidence_only, dM_W32_evidence_only, dO_W32_evidence_only, pattern_flags_W32_evidence_only_PROPOSAL, flags_differ_under_W32_evidence_only.
- Legacy: `GFC09_legacy_decomposition_R1_family`: Gar_T_genes_also_in_another_family_unit, Mac_T_genes_also_in_another_family_unit; `GFC09_plot_ready_paired_stacked_bars`: M_W32_evidence_only, R_W32_evidence_only, pattern_flags_W32_evidence_only_PROPOSAL, T_genes_also_in_another_family_unit; `GFC09_legacy_category_by_state_long`: search_scope.
- New tables per family: `network_edge_classes`, `ACCEPTANCE_by_check_kind`, `species_only_tally_two_candidate_definitions`, `GFC09_M_R_flags_by_evidence_set`. New legacy table: `GFC09_legacy_totals_rows_and_distinct_genes`.
- json: `pilot_summary_<FAM>` gains acceptance_by_check_kind, identity, network_edge_classes, occupancy_statement and three headline entries; no key removed.

## 5. Not fixed, and why
1. **W08 remains open at its root {missing provenance field}.** The run info of L08 records neither the run name nor an intended label; lane L08 was not edited. The gate can
   refuse a renamed copy only while the test folder it was copied from still exists with the same run info. The tables of the record and of `TEST_SMOKE_L08fixround_2026-12-01`
   are byte-identical (B4_end_to_end md5 694dec1d TRIM, 2abce850 CTL): a table md5 cannot tell them apart; only the run info differs. Fix at the source: L08 writes
   run_name and intended_label; `record_gate` already reads both.
2. **The column asked for gives 3, not 10** (section 2b): `only_candidates_lack_an_orthogroup` counts all four candidate types of the lane rule. The 10 groups are in the
   tables as species_only_class_same_OG_candidates_only_counterpart_loci = observed_only_no_candidate. A column under the strict H6 reading (three types) would need a rerun; not done (one rerun allowed).
3. W05, default scope: the tallies and the plot-ready Fig. 3B / 3D tables still carry both scopes with the whole-haplotype scope first. Which scope a figure uses changes a figure: coordinator.
4. W10: the checks that hold by construction (O6 sum, O5) are kept and labelled, not dropped. No new check covers the matched-component calls beyond the existing regression against L20.
5. W12b: the columns `<hap>_<category>_pseudogene_record` / `_unannot_candidate` were not renamed with a `_largest_cluster_only` suffix (a rename; the coordinator's scripts read these tables). Header line, `search_scope` column and the totals table say it instead. The 9 Gar / 8 Mac records on masked LG15 intervals are not in the header (not recomputed here).
6. W12c: `dT` has opposite signs in the O6 tables (Mac minus Gar) and the GFC09 tables (Gar minus Mac); both are named in every header and the O6 tables carry both column sets. Renaming is a board decision (B6.07).
7. W13: the dense synthetic NEG- of the neighbour window (0.051) is unchanged; `controls.py` and `regressions.py` were not rerun.
8. W04 (a residual group with one copy in the view) is a wording point for the text: not touched.
9. Only the run of record was rerun. The CHECK, T2, 13-taxa and smoke run folders keep their hogweave 0.1.0 outputs. The coordinator's figures were not redrawn; `SCHEMA_outputs_L35_2026-12-01.tsv` was not regenerated (section 4 lists the additions).

10. The rerun and the test suite imported the L08 code as lane L58 had left it at that moment (gfcgraph 0.7.2, work in progress, no L58 receipt yet) {execution version}. This
    round cannot separate "hogweave 0.1.1" from "gfcgraph 0.7.2" in the after outputs; the identical table bodies show that neither moved a count. If L58 changes
    the L08 code again, the headers of the record outputs name a code state (two pinned md5) that no longer exists on disk.
11. Registries (methods, results, work control) were not touched: `apply_receipts.py` and `build_work_control.py` were not run. No git commit was made.

## 6. Where things are
- Rerun (once): `D:\_WL_GFC_SD_closure_2026-11-29_data\L35_2026-12-01\RECORD_L14_RECORD_T1_17taxa_gfc071_2026-12-01\` (104 files); summaries (44) in `RESULTS\RECORD_L14_RECORD_T1_17taxa_gfc071_2026-12-01\`;
  log `D:\...\L35_2026-12-01\run_log_fix_round2_RECORD_2026-12-01.txt` (TRIM 71.1 s, CTL 87.9 s; exit 0).
- Before, kept: `...\RECORD_L14_RECORD_T1_17taxa_gfc071_2026-12-01_before_fix2\` (96 files); `...\GFC09_2026-12-01_before_fix2\` (3 bulk tables + `RESULTS_copy\`, the 9 small legacy tables).
- GFC-09 rerun (once): `RESULTS\GFC09_2026-12-01\` and `D:\...\L35_2026-12-01\GFC09_2026-12-01\`; log `run_log_fix_round2_GFC09_2026-12-01.txt`.
- Code: `code\hogweave\` (core.py, universe.py, gfc09.py, selfcheck.py new, __init__.py), `code\run_hogweave.py`, `code\run_gfc09.py`, `code\compare_before_after_fix2.py` (new), `code\tests\test_fixround2.py` (new), `code\CHANGES.md` (new).
- Commands: `python -X utf8 -B run_hogweave.py --run-dir <B4 record folder> --of-record`; `python -X utf8 -B run_gfc09.py --pilot-run RECORD_L14_RECORD_T1_17taxa_gfc071_2026-12-01`.
