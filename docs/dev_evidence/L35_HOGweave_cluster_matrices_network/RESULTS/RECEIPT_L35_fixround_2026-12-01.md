# Receipt L35, fix round (verifier findings F1-F8 + author additions "GFC-09", sections O and P), 2026-12-01

One bounded round, as asked. Code and tests only. **Every real-data number is CHECK or PROVISIONAL** (check-run groups, pre-freeze catalogue).
Work only in the lane folder and `D:\_WL_GFC_SD_closure_2026-11-29_data\L35_2026-12-01\`; one process at a time; no install, WSL, Galaxy, docx.
The first receipt (`RECEIPT_L35_2026-12-01.md`) stays as written; where the two differ, this one is the current state.

## 1. Verifier findings
| # | State | What changed | Test | File |
|---|---|---|---|---|
| F1 species-only classes | TESTED + rerun (CHECK) | A group seen in one haplotype is now `observed_only_no_candidate`, `observed_only_with_unresolved_candidate` or `unknown` (no matched counterpart locus to inspect). Candidates, counted by type: ungrouped copies of the same orthogroup; same-orthogroup copies in a residual (or unknown-kind) group; copies without an orthogroup; at the counterpart locus also pending / not-in-a-tree copies of another orthogroup. Two scopes as columns (`species_only_class` = whole other haplotype; `species_only_class_counterpart_loci`). The first-round rule is kept in `state_other_hap_rule_before_fix`. FIG3B / FIG3D recomputed (column `candidate_scope`). | `tests.test_fixround.F1_SpeciesOnly` (4) | `core.candidates`, `repertoire`, `shared_private`, `group_tally` |
| F2 `--of-record` gate | TESTED | Refused, before any folder is made, when the name starts (any letter case) with a never-of-record prefix, or a column of the L08 schema is absent, or `B4_copy_states` is missing, or the run info is missing / `gfcgraph_version` below 0.7.0. A missing table stops the run with no folder, with or without `--of-record`. The label RECORD exists only after the gate passes. | `F2_RecordGate` (6; one on the real check folder written in lower case) | `universe.record_gate`, `run_hogweave.main` |
| F3 widened window | TESTED (synthetic); no pilot number moves | A window built with fewer than 3 one-to-one pairs within 300 kb of the lead locus gives no match: relation `window_widened: unresolved` (cluster stays R) unless W32 evidence joins the same two loci. No second independent anchor set exists, so W32 agreement is the only confirmation. The verifier's adjacent-locus plant is a control (D). New standard table `M_by_positional_evidence`. | `F3_WidenedWindow` (2) | `graphlayer.oto_evidence`, `inner_pairs`, `confirm_widened`; `controls.adjacent_route` |
| F4 fallback residual list | TESTED | The list is used only when every group holding a listed copy is made only of listed copies of one listed group with agreeing size (a listed copy without a group, e.g. on an excluded interval, is tolerated) and at most half of the listed copies lack a group (PROPOSAL). Otherwise every group of the run has kind `unknown`: a class of its own in every table and tally, never "hog", with a header line `GROUP KIND UNKNOWN IN THIS RUN`. Fits: T1 (TRIM 20 groups / 140 copies; CTL). Does not fit: T2, 13-taxa. | `F4_ResidualList` (5) | `universe.residual_list_fit`, `core.GROUP_CLASSES` |
| F5 occupancy | TESTED | Count rows carry called / tested (tested = groups with >= 2 copies in cluster loci of the haplotype); residual and unknown-kind groups apart; NEG- label shuffle within subset tree x haplotype (200 draws) in `NEG_occupancy_label_shuffle`. | `F5_Occupancy` (2) | `core.occupancy_summary`, `occupancy_shuffle_null` |
| F6 two conventions | TESTED | `*_M_convention_V2a_PROPOSAL`, `*_R_convention_V2a_PROPOSAL` beside the unchanged default, in `spatial_decomposition` and the GFC-09 tables. | `F6_F7_Conventions` | `core.tmudr`, `gfc09.decompose` |
| F7 unknown never 0; old labels | TESTED | `n_groups` blank in rows of copies (FIG3B / FIG3D / tally). Small-cluster table has `old_figure_label` H1-H4 (L22 legend, verifier's check), orthogroup, class and candidate counts. | `F1...test_tally_three_classes...` | `run_hogweave.figure_tables`, `small_cluster` |
| F8 regressions | TESTED | New fixture regression of the coordinate-overlap route (known answer: label filter, below-minimum side = relation, several loci, one-to-two component). Statement below. | `F8_CoordinateRoute` | `tests\test_fixround.py` |
What the two historical regressions test: R1 (L20 285 / 6 / 13 / 5 / 1 / 1) = the conversion of supported lines into edges and the component builder, loci taken by W32 id;
it does NOT test the pilot's coordinate route (now covered by the F8 fixture only). R2 (W34 rule B 252 / 252) = the aggregator's sums with each cluster's class taken
from the W34 table; it does NOT test this lane's loci, components or classes. Neither validates a pilot class.

## 2. Author additions (GFC-09; tables only, no figure)
| Addition | State | File |
|---|---|---|
| A T, M, U, D, R, O, f_clustered, f_matched, delta decomposition (Gar minus Mac) per family / orthogroup / group and haplotype | TESTED (fixture) + run: legacy 126 family units, 1,555 orthogroup rows, 1,930 historical-group rows; pilot both families (CHECK). U = 0 with the reason in every header. | `GFC09_legacy_decomposition_R1_family_*`; D: `..._R2_R3_subfamily_*`; pilot `GFC09_spatial_decomposition_<FAM>_*` |
| B states kept apart in every category | done: legacy column `state` of the W34 table (intact / disrupted / orf_not_checked / pseudogene_record / unannot_candidate; the last two outside T); pilot `copy_class` and the integrity record | columns `<hap>_<category>_<state>`; long tables `GFC09_*category_by_state_long*` |
| C one-to-many / many-to-many kept, type column; no gain / loss wording | done (legacy: 218 one-to-one, 17 one-to-many, 4 many-to-many components; a test greps the code for the two expressions) | `GFC09_component_types_all_families_*` |
| D pattern flags (PROPOSAL) after the distribution | IMPLEMENTED; thresholds are proposals, 27-setting sweep | `GFC09_distribution_of_quantities_*`, `GFC09_pattern_flag_counts_and_sweep_*` |
| E scope: pilot (network catalogue) and catalogue-wide (legacy), universe column | done; never mixed without the column | all GFC09 tables |
| F per-resolution counts R1-R6 + scatter table | IMPLEMENTED (R7 not built; legacy R3 = historical groups of unknown kind) | `GFC09_resolution_counts_all_families_*`, `GFC09_plot_ready_scatter_R1_family_*`; D: full scatter |
| G paired stacked bars + shortlist per flag | IMPLEMENTED | `GFC09_plot_ready_paired_stacked_bars_*`, `GFC09_shortlist_families_per_flag_*` |
| H methods-card draft | IMPLEMENTED (draft; not registered) | `GFC09_2026-12-01\METHODS_CARD_DRAFT_GFC-09_2026-12-01.md` |
Sign: the GFC-09 tables use **Gar minus Mac** (coordinator instruction); the first-round O6 tables (`spatial_decomposition_*`) keep Mac minus Gar (W34 / atlas).
Each table names its convention in a column or header. One convention for both is an open point.

## 3. Tests and controls
`Ran 66 tests in 111.711s  OK` (`RESULTS\test_output_fixround_2026-12-01.txt`): 26 first-round fixtures (3 updated to the new columns), 12 integration, 28 fix-round.
Acceptance: 323 PASS / 1 INFO / 0 FAIL in each of the four rerun folders (T1, T2, 13-taxa, L08-fix smoke).
> **CORRECTION (fix round 2, 2026-12-01; second verifier W10).** "323 PASS" is bookkeeping, not validation {definition}: 96 checks hold by construction, 144 compare two counts
> of the same data, 80 are partition invariants, 3 are external known answers (TRIM only). From hogweave 0.1.1 every check carries its kind and totals are printed per kind.
Controls (`CONTROLS_correspondence_2026-12-01.tsv`; synthetic or shuffled, not real-data validation): A 7 POS- cells pass (adjacent_pair 48 / 60 = 0.80), NEG- 0 / 233;
B 4 POS- cells 60 / 60; **B NEG- dense synthetic shuffle 74 / 1,440 = 0.051 (CI 0.041-0.064): still FAILS** (was 0.068 before the guard); D verifier plant: NEG- 0 / 40 in all
8 cells (was 40 / 40 at 550 and 800 kb, sparse), POS- dense 40 / 40 in 4 cells, sparse strict cell NOT JUDGED (the guard declines to match A), sparse "no merge, B-B'
matched" 40 / 40 in 4 cells; C real pairs shuffled: TRIM 3 / 1,520, CTL 6 / 1,720.

## 4. Pilot numbers that changed (CHECK; T1 17 taxa; inclusive, gap 500 kb >= 3, recovered)
Loci, components, T / M / U / D / R: unchanged (no widened window between cluster loci in the pilot: 0 relations).
| Species-only groups (not residual) | old: observed_only / unknown | new: no candidate / with unresolved candidate / unknown |
|---|---|---|
| TRIM seen only in Gar (28) | 19 / 9 | 0 / 25 / 3 |
| TRIM seen only in Mac (9) | 7 / 2 | 0 / 7 / 2 |
| C-type lectin seen only in Gar (21) | 3 / 18 | 0 / 16 / 5 |
| C-type lectin seen only in Mac (5) | 2 / 3 | 0 / 4 / 1 |
Both scopes give the same counts. Residual groups (apart): TRIM Gar 1 with candidate + 3 unknown, Mac 1 with candidate. No species-only group of either family is free of candidates.
> **CORRECTION (fix round 2, 2026-12-01; second verifier W05).** "No species-only group is free of candidates" and "both scopes give the same counts" are consequences of the
> candidate rule, not results: copies without an orthogroup count as candidates and sit at the counterpart loci of the recovered stage {definition}. Under the narrower
> definition (same-orthogroup candidates only) the run of record has 10 species-only groups without a candidate (TRIM Gar 5, Mac 2; C-type lectin Gar 2, Mac 1). See `RECEIPT_L35_fix_round2_2026-12-01.md`.
Author's case (small TRIM cluster, all of orthogroup OG0000461): H3 = N12.ga61e3589 (0 / 3) and H4 = N12.gbea599c6 (2 / 0) both read
`observed_only_with_unresolved_candidate`. H3 faces at the Gar locus 3 copies of residual H2 (N12.g35998be2, 3 / 2), 2 copies without an orthogroup and 2 pending /
not-in-a-tree copies; H4 faces at the Mac locus 2 copies of H2, 1 without an orthogroup, 2 pending / not in a tree. H1 = N12.g1117030c (1 / 0) reads the same.
| M by evidence | W32 only | window only | both | either (reported) | by the window alone | R reported | R with W32 only | M under V2a convention |
|---|---|---|---|---|---|---|---|---|
| TRIM Gar (T 302) | 223 | 218 | 210 | 231 | 8 | 10 | 18 | 241 |
| TRIM Mac (T 270) | 197 | 191 | 184 | 204 | 7 | 13 | 20 | 214 |
| CTL Gar (T 364) | 131 | 206 | 131 | 206 | 75 | 40 | 115 | 215 |
| CTL Mac (T 351) | 145 | 215 | 145 | 215 | 70 | 38 | 108 | 223 |
Occupancy: groups in more than one cluster locus of one haplotype = 0 of 11 testable rows (TRIM: Gar 0 / 9, Mac 0 / 2) and 0 of 11 (CTL: 0 / 6, 0 / 5); residual groups apart:
TRIM 2 / 10 and 0 / 9, CTL 0 / 8 and 1 / 6. Label-shuffle null: TRIM median 5 (95 % 3-7) called, P_low 0.005 (= 1 / 201); CTL median 2 (1-4), P_low 0.015.
> **CORRECTION (fix round 2, 2026-12-01; second verifier W14).** The numbers of this paragraph are those of the CHECK run (L14_CHECK_T1_17taxa) and do not apply to the run
> of record {data version: groups of the record}. On the run of record (L14_RECORD_T1_17taxa_gfc071; inclusive, gap 500 kb >= 3, recovered): TRIM 0 of 12 tested rows, shuffle
> median 5 (2.5-97.5 % 3-7), permutation P_low 0.005 (200 draws; resolution 1 / 201 = 0.005); C-type lectin 0 of 15 tested rows, shuffle median 1 (0-3), P_low 0.21 (0.2139).
> For C-type lectin the observation does NOT differ from the label shuffle: "no tree group (not residual) occupies more than one cluster locus" is informative for TRIM only.
> The tables now print this per family (`NEG_occupancy_label_shuffle_<FAM>_*`, columns P_resolution, reading_PROPOSAL, statement). See `RECEIPT_L35_fix_round2_2026-12-01.md`.
T2 and 13-taxa runs: every group now has kind unknown (residual list does not fit); L08-fix smoke tables: TRIM species-only 25 + 5 unknown (Gar), 8 + 3 (Mac), none without candidates.

## 5. GFC-09 numbers
Pilot (CHECK; delta = Gar minus Mac):
| Family, stage | Gar T = M + U + D + R | Mac T = M + U + D + R | f_matched Gar / Mac | dT = dM + dU + dD + dR | Flags (PROPOSAL) |
|---|---|---|---|---|---|
| TRIM recovered | 302 = 231 + 0 + 61 + 10 | 270 = 204 + 0 + 53 + 13 | 0.76 / 0.76 | 32 = 27 + 0 + 8 - 3 | predominantly within matched clusters |
| TRIM annotated | 248 = 187 + 0 + 59 + 2 | 226 = 164 + 0 + 52 + 10 | 0.75 / 0.73 | 22 = 23 + 0 + 7 - 8 | predominantly within matched clusters |
| C-type lectin recovered | 364 = 206 + 0 + 118 + 40 | 351 = 215 + 0 + 98 + 38 | 0.57 / 0.61 | 13 = -9 + 0 + 20 + 2 | predominantly outside; opposing inside and outside |
| C-type lectin annotated | 288 = 146 + 0 + 110 + 32 | 253 = 136 + 0 + 90 + 27 | 0.51 / 0.54 | 35 = 10 + 0 + 20 + 5 | predominantly outside |
The C-type lectin flags depend on M, which rests on the neighbour-window evidence.
Legacy catalogue (126 family units, annotated copies; PROVISIONAL): totals Gar 3,856 = 2,318 + 0 + 1,003 + 535; Mac 3,662 = 2,119 + 0 + 993 + 550.
Distribution over units: dT median 1 (IQR 0-3; range -13 to 28; 74 units with more Gar, 30 equal, 22 more Mac); dM median 1 (0-2; -7 to 42); dO median 0 (0-0; -55 to 26);
f_matched median 0.86 in both haplotypes (IQR 0.67-1.0); share of the difference within matched clusters median 0.85 (IQR 0.56-1.0; 99 units with a difference);
dM and dO of opposite sign in 30 units, same sign in 16; dT = 0 with dM != 0 in 3.
Flags at the default PROPOSAL parameters (not exclusive; 1 unit has two): within matched clusters 32; outside 7; opposing 4; similar totals / different distribution 7; none 77.
Over the 27-setting sweep: 8-42; 4-8; 1-10; 2-13; none 62-111. Largest per flag: within = chymotrypsin-like protease ctrl-1 (T 23 / 11, dM 11), trim39-like, cd276 antigen;
outside = zinc finger (T 622 / 594, dM 2, dO 26), butyrophilin subfamily a1-like, histone h2b-like; opposing = histone (dM 42, dO -55), class histocompatibility antigen,
microfibril-associated glycoprotein; similar totals = intelectin-like, amine sulfotransferase-like, myelin-associated glycoprotein-like.

## 6. Schema of the new outputs
Per family and run (D: full, copy in `RESULTS\<run>\`): `M_by_positional_evidence` (family, view, stage, hap, T, M_W32_only, M_window_only, M_both_W32_and_window, M_either_reported,
M_moved_by_the_window_alone, M_moved_by_W32_alone, R_reported, R_under_W32_only, loci_matched_by_the_window_alone); `NEG_occupancy_label_shuffle` (observed_called, observed_tested,
null_median_called, null_q025, null_q975, draws, P_low, seed, n_strata); `GFC09_spatial_decomposition` (universe, family, view, stage, level, unit, unit_kind, Gar_ / Mac_ T M U D R O
f_clustered f_matched, dT dM dU dD dR dO, delta_direction, d_f_matched, share_of_difference_within_matched, pattern_flags_PROPOSAL, flag_* booleans, flag_numbers,
flag_parameters_PROPOSAL, `<hap>_<category>_<state>`, `<hap>_T_<state>`, `<hap>_records_not_in_T`, `*_convention_V2a_PROPOSAL`, check_sums, U_note, delta_convention);
`GFC09_category_by_state_long` (D: only); `GFC09_component_types`; `GFC09_resolution_counts` (resolution, quantity, Gar, Mac, difference_Gar_minus_Mac);
`GFC09_scatter_by_resolution` (resolution, unit, unit_kind, n_Gar, n_Mac, state; NA never 0).
Changed tables: `group_repertoire_classes` / `species_only_groups` (+ species_only_class, species_only_class_counterpart_loci, n_counterpart_loci, cand_* by type and scope,
state_other_hap_rule_before_fix; column state_other_hap removed); `shared_private_comparison` (+ observed_only_class, cand_*); `group_tally_*` and FIG3B / FIG3D
(+ candidate_scope; categories `species-only: observed only in <hap>: <class>`; a third group class for unknown kind); `group_locus_occupancy_summary` (+ called, tested);
`spatial_decomposition` (+ V2a columns); `neighbour_windows` (+ n_inner_pairs, widened); `cluster_correspondence` (rows of type `oto_neighbour_window_widened`);
`cluster_network_edges` (edge type `uncertain_window_widened`); `small_cluster_*` (+ old_figure_label, orthogroup, classes, cand_*).
Catalogue-wide: `RESULTS\GFC09_2026-12-01\` (8 tables + the methods-card draft); D: `GFC09_2026-12-01\` (R2 / R3 decomposition, long states, full scatter).

## 7. Commands (the one-command rerun for the run of record is unchanged)
```
cd F:\data\_WL_GFC_SD_closure_2026-11-29\L35_HOGweave_cluster_matrices_network\code
python -B run_hogweave.py --run-dir "<B4 run-of-record folder>" --of-record      # refused unless the folder passes the gate of section 1, F2
python -B run_gfc09.py --pilot-run RECORD_<that folder name>                       # catalogue-wide GFC-09 tables + the pilot rows of that run
python -B regressions.py ; python -B controls.py ; python -B -W ignore -m unittest tests.test_core tests.test_integration tests.test_fixround
```

## 8. Open (did not fit, or needs a decision)
1. The dense synthetic NEG- of the neighbour window still fails at 0.051; the evidence type stays a PROPOSAL. C-type lectin M: 75 / 70 copies rest on it alone.
2. Sign convention: GFC-09 tables Gar minus Mac, O6 tables Mac minus Gar. Which one for all?
3. Flag thresholds and whether the flags are used as classes (author: decide after the distribution).
4. Species-only scope for the figure: with the whole-haplotype scope no group is free of candidates in either family, and the counterpart-locus scope gives the same counts.
5. Residual-list fit rule (at most half of the listed copies without a group) is a new PROPOSAL threshold.
6. Category U (callable absence) remains not operational; unmatched vs unresolved is not validated.
7. Catalogue-wide universe is the legacy catalogue (annotated copies, W32 classes); no B4 groups beyond the pilot; R7 and SD-block edges not built.
8. The verifier did not re-check this round.
