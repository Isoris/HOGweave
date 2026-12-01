# Receipt L08: B4 residual kind, loss-aware root set, per-copy state (2026-12-01)

Fifth worker on lane L08 (Fable, code + tests only). Task = FABLE TASK 1 of `HANDOFF_gene_clusters_HOG_network_to_Fable_2026-12-01.md`:
the change request `L28_duplication_age_bracketed\RESULTS\CHANGE_REQUEST_L08_B4_root_set_and_residual_flag_2026-11-30.md`
(coordinator decisions 33 and 39) and the per-copy state asked by the author on 1 Dec (`AUTHOR_INPUT_HOGweave_2026-12-01.md`, section D
points 2-4). **No run of record was made.** Every count on real trees below comes from a TEST folder on the 33 staged test trees and an
unfrozen catalogue (method validation, not a family count). Synthetic trees are not real data.
Edits only under `L08_copy_catalogue_hog_graph\` (code, tests, RESULTS, RESUME_STATE, one ITEMS file). L28, L14, L22 untouched; no
`L14_CHECK_*` / `L14_RECORD_*` folder written; no install, WSL, Galaxy, .docx; `apply_receipts.py` / `build_work_control.py` not run.
Copies of every file before the change: `D:\_tmp_hog_L08fix_2026-12-01\before\` (md5 `..\MD5_before.txt`). Package version 0.6.0 -> 0.7.0.
Items with state and evidence: `ITEMS_L08_B4_fix_2026-12-01.tsv` (lane folder).

## 1. What changed (file, function)
| File (under `code\`) | Function / object | Change |
|---|---|---|
| `gfcgraph\stability.py` | `configurations_from_trees` | every configuration also carries `group_kinds` {anchor: (kind, flags)} of `reconcile.Rooted.hogs` and `root_spec`. The partition is built in the same loop as `reconcile.partition_of` (unchanged values). |
| `gfcgraph\b4.py` | constants | `CORE_ROOTS = ("min_dup_min_loss",)` = root set of the stored scheme; `DEFAULT_ROOTS` keeps its NAME AND VALUE (min_dup, min_dup_min_loss, midpoint) and is now the sensitivity set (`SENSITIVITY_ROOTS`): the L28 and L14 scripts import `b4.DEFAULT_ROOTS` as "the B4 root set as run", so changing its value would have changed their reruns without a word {execution version}. `RESIDUAL_TEXT`, `RESIDUAL_SCOPE(S)`, `ASSIGNMENT_STATES`, `ASSIGNMENT_CAUSES`, `REASON_CODES`, `REASON_VOCABULARY`. |
| `gfcgraph\b4.py` | `process_tree` | default `roots=CORE_ROOTS`; new arguments `sensitivity_roots` (default the full root set; `None` = not run) and `residual_scope`. Per level: groups identical under every core root (stored), and beside them the same extraction under the full root set (`levels[L]["full_root_set"]`, never stored). Kind and flags of every stored group (`levels[L]["kinds"]`); hog node attributes `kind`, `flags`, `stability_state` (= residual text for a residual group), `stability_state_by_scores`, `root_stable_under_full_root_set`. Stability configurations (topology, taxon panel, repertoire) run under the core roots. Copies table: 10 columns appended. New return keys `root_specs`, `sensitivity_root_specs`, `root_set`, `sensitivity`, `residual_scope`. |
| `gfcgraph\b4.py` | `group_kind_over`, `root_specs`, `assignment_state`, `split_reasons`, `reason_codes`, `exclusion_reason`, `state_outside_trees` (new) | kind of a member set over rooted readings; closed-vocabulary state of a leaf copy; reason codes from RECORDED texts; state of a catalogue copy that is not a leaf. |
| `gfcgraph\b4.py` | `figure_tables` | leaves: `group_kind`, `group_flags`, `assignment_state`, `assignment_cause`, `discovery_source`; colour keys: `group_kind`, `group_flags`, `stability_by_scores`. |
| `gfcgraph\b4.py` | `group_provenance` | runs the roots of the stored scheme (`result["root_specs"]`; argument `roots` default `None`); 13 columns appended to `PROVENANCE_COLUMNS`. |
| `gfcgraph\__init__.py` | exports, version | `CORE_ROOTS`, `SENSITIVITY_ROOTS`, `RESIDUAL_TEXT`, `ASSIGNMENT_STATES`, `ASSIGNMENT_CAUSES`, `REASON_VOCABULARY`; `__version__ = "0.7.0"`. |
| `validation\b4_rebuilt_trees.py` | `run_family`, `__main__` | appended columns in `B4_copies`, `B4_stability_groups`, `B4_trees`, `B4_end_to_end`, `B4_figure_leaves`, `B4_figure_colour_keys`, `B4_group_provenance`; two new tables `B4_copy_states_<FAM>.tsv`, `B4_root_set_sensitivity_<FAM>.tsv`; reads `<FAM>_not_in_any_tree.tsv` (reasons recorded by the subset step); run info gains `b4_code`, `gfcgraph_version`, `residual_scope`, `root_set`, `copies_by_assignment_state`, `copies_not_in_tree_by_reason_code`, `primary_level_totals`. Command line unchanged. |
| `validation\b2_family_repertoire.py` | `run_family` | each catalogue row keeps `candidate_record_sources` (source text of every candidate row of the copy, verbatim). In memory only: no table of this script changes. |
| `validation\b4_planted_cells.py` (new) | `planted_trees`, `planted_graph`, `run_cells`, `check_against_l28`, `main` | the 11 planted cells through `b4.process_tree`; command of the 200-replicate run. The tree builder of L28 (`l28_pos_control.build` + `l28_b4_planted`) is rewritten here line for line (L28 is not imported); same seed, same trees. |
| `tests\test_b4_residual_rootset.py` (new) | 18 tests | section 4. |
| `tests\test_b4.py` | 2 expectations | `n_roots > 2` -> `n_roots == 2` and `full_root_set n_roots > 2` (the stored scheme now has 1 loss-aware root + the outgroup root on that fixture); the exact column list of the copies table -> the 9 earlier columns in the same order + the 10 appended. |
| `tests\test_group_provenance.py` | 1 expectation | `duplication at e3-5 (92/100) x8` -> `x2` (8 roots of the full set -> 2 roots of the stored scheme). |
Not changed: `reconcile.py` (the method), `settings.py` (see section 9, point 1), the catalogue, eligibility, subsets, views, the scheme name string.

### Rule as coded
- **Root set.** Stored scheme = groups whose member set is identical under EVERY root of: `min_dup_min_loss` (fewest duplications, then fewest losses, every tie kept) + the outgroup root (*Trichomycterus rosablanca*) where it can be applied. No tied root is picked: a copy whose group differs between these roots is `unresolved_by_root`. The full root set (min_dup ties + min_dup_min_loss ties + midpoint + outgroup) is run beside it and reported; it changes no stored group.
- **Residual.** A stored group is `residual` when `reconcile.Rooted.hogs` calls it residual (an unresolved duplication, i.e. support under SH-aLRT 80 / UFBoot 95, at or above the level lies inside it) in ANY reading of the tree as delivered under the core roots. It then has `group_kind = residual`, at least the flags `low_support_inside;unresolved_node_inside;residual_under_core_roots`, and the state text `residual: may hold > 1 ancestral gene` wherever a stability word was written. The score-based word (stable / conditional / unstable) is kept beside it in a `..._by_scores` column.
- **Where else it was residual (flag only, kind unchanged):** `residual_under_sensitivity_roots` (a reading of the full root set) and `residual_in_other_configuration` (another topology, taxon panel or repertoire). `residual_scope="any_reading"` makes these two count for the kind as well. It is NOT the default, on the evidence of planted cell B4-7 (section 5): under `any_reading` a correct two-group answer comes back as residual in 11 of 20 replicates (right 8 of 20; under `core_roots` right 19 of 20), because roots of the sensitivity set that lie inside the tree turn low-support branches into unresolved duplications. This choice is a coordinator / author decision (section 9, point 2); the numbers under both scopes are in section 6.

## 2. SCHEMA FOR READERS (L22, L18, L28, L14; final names)
All tables: `RESULTS\rebuilt_trees_TRIM_CTL_2026-11-29\<run folder>\<table>_<FAM>.tsv`, FAM = TRIM | CTL, tab-separated, comment lines start with `#`.
**No existing column was renamed, dropped or moved before another existing column; every new column is appended after the existing ones** (checked on both families against `L14_CHECK_T1_17taxa_2026-12-01`, section 6). Values of two existing columns can now hold a new text (marked ** below).

### 2.0 NEW SINCE 0.7.0 (gfcgraph 0.7.1, fix round after the verifier; copy of section 5 of RECEIPT_L08_fixround_2026-12-01.md, which is the current text)
**Superseded by 0.7.1:** the default residual scope is `core_roots_all_configs` (not `core_roots`): wherever sections 1, 2.1, 6, 7 and 9 of this receipt say that a group residual only in another configuration keeps kind hog / singleton, that is the 0.7.0 behaviour; the scheme id is no longer `...|every_root_of_the_ensemble|...`; the smoke folder of 0.7.1 is `TEST_SMOKE_L08fixround_2026-12-01` (48 residual groups / 247 copies).
Everything of section 2 of the base receipt stands, with these changes. Old columns keep name and position; new columns are appended after the 0.7.0 columns in every table.
| Where | New in 0.7.1 |
|---|---|
| **Which column to read** | Per copy: `state_with_kind` (or `assignment_state`, or `group_kind`). **Never `state` alone**: a copy of a residual group keeps `state = assigned`. |
| `B4_copies` | `state_with_kind`: `assigned: group of kind hog` \| `assigned: group of kind singleton` \| `assigned: residual group (may hold > 1 ancestral gene)` \| `unresolved_by_root` \| `excluded_interval` \| `not_grouped_at_this_level`; `group_N0_kind` (`hog` \| `singleton` \| `residual` \| empty; one such column per non-primary level) |
| `B4_end_to_end`, `B4_copy_states` | `group_state_with_kind` (same values; empty for a copy that is not a leaf), `group_N0_kind`; `B4_copy_states` also `group_N0` |
| `B4_figure_leaves` | `state_with_kind` (`not a catalogue copy` for such a leaf) |
| `B4_views` | `group_kind` (count rows with `residual` apart) |
| `B4_stability_groups` | no new column. `group_kind` now follows ONE rule for stored and non-stored member sets; new flag value `residual_outside_the_scope` (a non-stored set residual only under a sensitivity root; its kind is not residual) |
| `B4_trees` | `residual_scope`, `residual_groups_<scope>` and `copies_in_residual_groups_<scope>` for the three scopes, `groups_one_gar_one_mac_not_residual`, `gfcgraph_version` |
| `B4_root_set_sensitivity` | the same six scope columns and `groups_one_gar_one_mac_not_residual`, appended |
| **`B4_residual_scopes` (NEW)** | `subset_id` (`ALL SUBSETS` for the three total rows), `level`, `residual_scope`, `is_the_scope_of_this_run`, `groups_root_stable`, `copies_in_groups`, `residual_groups`, `copies_in_residual_groups` |
| column `scheme` / `group_scheme` (every table) | new id format (section 1, F3). **Value change**: no scheme string of a 0.7.1 run equals one of an earlier run. Group ids (`N12.g<md5 of the member set>`) are unchanged, so equal group ids still mean equal member sets. A reader that stored scheme strings (L22 label registry) must key on `subset_id` + group id. Nothing in the id uses `:`; fields are separated by `\|`. |
| `group_kind` (every table) | same vocabulary; the rule behind `residual` is now scope `core_roots_all_configs` (6 more groups / 13 more copies on the test trees) |
| `group_flags` | unchanged vocabulary; `residual_in_other_configuration` now implies kind residual; `residual_under_sensitivity_roots` alone never does |
| `discovery_source` | name and values unchanged. Meaning stated: annotation evidence of the catalogue row (lifton / braker3 / lifton_pseudogene / candidate / wl06_h1; miniprot in a production build), NOT the recovery method. |
| `B4_run_info_<FAM>.json` | `gfcgraph_version` 0.7.1, `residual_scope` core_roots_all_configs, `residual_by_scope`, `groups_one_gar_one_mac_not_residual`, `note_one_gar_one_mac_groups`, `scheme_id_format` |
| Reader helper | `import gfcgraph as G; G.assert_run_compatible(run_dir)` raises `G.RunIncompatible` (reason in the message) when the folder has no run info, a version under 0.7.1, or lacks `group_kind` / `assignment_state` in `B4_copies`; `same_as=[other folders]` also requires the same version, root set and scope. `G.run_info(run_dir)` returns the run info per family. |

### 2.1 Vocabularies
| Column | Values |
|---|---|
| `group_kind` | `hog` (two or more copies) \| `singleton` (one copy) \| `residual` (may hold more than one ancestral gene; never stable) \| empty (the copy has no group) |
| `group_flags` | semicolon-separated, empty when none. Reconcile flags of the core-root readings: `discordant`, `polytomy`, `low_support_inside` (an unresolved duplication somewhere inside, at any depth), `unresolved_node_inside` (only on kind residual). Then, where the member set was residual: `residual_under_core_roots`, `residual_under_sensitivity_roots`, `residual_in_other_configuration`. A group of kind hog / singleton can carry the last two (caution flags). In `B4_stability_groups` a member set that is not a stored group can carry `residual_in_a_configuration`. |
| `assignment_state` | `assigned_root_stable_group` \| `in_residual_group` \| `unresolved_after_analysis` \| `leaf_excluded_from_assignment` \| `not_in_tree` \| `analysis_not_completed` |
| `assignment_cause` | empty \| `unresolved_by_root` \| `gar_mac_level_not_assessable` \| `not_grouped_at_this_level` \| `unresolved_duplication_inside_group_support_below_rule` (with in_residual_group) \| `excluded_copy` \| `no_tree_file_delivered_for_the_subset` (with analysis_not_completed) \| `no_requested_level_assessable` \| `see_reason_code` (with not_in_tree) |
| `reason_code` | semicolon-separated, in the recorded order; filled for `not_in_tree` and `leaf_excluded_from_assignment`, empty otherwise: `long_spliced_alignment_rule`, `excluded_assembly_interval`, `duplicate_record_of_one_copy`, `isoform_not_chosen`, `membership_rejected`, `no_protein_sequence`, `internal_stop_codon`, `unknown_residues_above_limit`, `low_complexity_sequence`, `fragment_below_length_limit`, `length_outlier_above_limit`, `no_family_domain_in_annotation`, `subset_without_supported_candidate_or_family_domain`, `subset_without_eligible_gar_mac_copy`, `subset_below_minimum_tree_size`, `in_no_revised_group`, `recorded_reason_without_code` (a recorded text outside this table; the text is shown), `not_recorded` (no step recorded a reason) |
| `discovery_source` | semicolon-separated evidence sources of the catalogue copy, as the catalogue names them: `lifton`, `braker3`, `lifton_pseudogene`, `candidate` (a row of a candidate table), `wl06_h1` (in a production build also `miniprot`) |
| `state` (existing, unchanged values) | `assigned` \| `unresolved_by_root` \| `excluded_interval` \| `not_grouped_at_this_level`. A copy of a residual group keeps `state = assigned` (it has a group id); the reader must look at `group_kind` or `assignment_state`. |
| `group_stability` ** (existing column) | `stable` \| `conditional` \| `unstable` \| **`residual: may hold > 1 ancestral gene`** (new text, for every copy of a residual group) \| empty |
| `state_full_root_set` | `assigned` \| `unresolved_by_root` \| `excluded_interval` \| `not_grouped_at_this_level` \| `not_run` |
| `root_stable_under_full_root_set`, `root_stable_under_core_roots` | `yes` \| `no` \| `not_run` |

### 2.2 Columns appended per table (in this order, after the existing columns)
| Table (rows) | Appended columns |
|---|---|
| `B4_copies` (one row per catalogue copy that is a leaf of a processed tree) | `group_kind`, `group_flags`, `group_stability_by_scores` (stable / conditional / unstable from the scores, also for a residual group), `assignment_state`, `assignment_cause`, `reason_code`, `discovery_source`, `root_set` (text naming the root set of the stored scheme), `state_full_root_set`, `group_full_root_set` (group id of the copy under the full root set; same id rule `<level>.g<md5 of the member set, 8 chars>`, so equal ids = equal member sets) |
| `B4_end_to_end` (one row per catalogue copy of the family) | `group_kind`, `group_flags`, `group_stability_by_scores`, `assignment_state`, `assignment_cause`, `reason_code`, `reason_recorded_text` (the recorded text, verbatim; several joined by ` \| `), `reason_recorded_at` (the pipeline step and table that recorded it), `broad_eligibility_reasons` (reasons of the broad eligibility step of the same run, shown beside), `state_full_root_set`, `group_full_root_set`, `discovery_source`, `discovery_linked_sources`, `discovery_candidate_tables` (L13 TRIM16_CTL_GROUPS / additional candidate (L12) / WL06 H1 merge_missed_copies), `discovery_records` (source text of every candidate row of the copy, verbatim, joined by ` \|\| `; the W38 route letters Ra-Re are written as in the source) |
| **`B4_copy_states` (NEW; one row per catalogue copy of the family = the rows of `B4_end_to_end`)** | `copy_id`, `hap`, `chrom`, `start`, `end`, `strand`, `gene_id`, `copy_class`, `membership_state`, `excluded_interval`, `subset_id`, `leaf_id`, `tree_state`, `assignment_state`, `assignment_cause`, `reason_code`, `reason_recorded_text`, `reason_recorded_at`, `broad_eligibility_reasons`, `group_scheme`, `group_level`, `group`, `group_kind`, `group_flags`, `group_stability`, `group_stability_by_scores`, `state_full_root_set`, `group_full_root_set`, `discovery_source`, `discovery_linked_sources`, `discovery_candidate_tables`, `discovery_records`. **This is the companion table of Task 1b: the place where every catalogue copy has its state, reason and discovery source.** Join key `copy_id`. |
| `B4_stability_groups` (every member set seen in a configuration) | `group_kind`, `group_flags`, `state_by_scores`, `readings_with_group`, `readings_residual`, `root_stable_under_core_roots` (yes = it is a stored group), `root_stable_under_full_root_set`. Existing column `state` ** = `residual: may hold > 1 ancestral gene` for a residual member set. Note: `root_score` is now the share over the core roots. |
| `B4_group_provenance` (one row per stored group x level) | `group_kind`, `group_flags`, `group_stability_by_scores`, `root_set`, `kind_under_core_roots`, `core_readings_residual`, `sensitivity_root_set`, `n_sensitivity_roots_run`, `n_sensitivity_roots_with_group`, `sensitivity_readings_residual`, `root_stable_under_full_root_set`, `other_configurations_with_group`, `other_configurations_residual`. Existing columns `n_roots_run`, `roots_with_group`, `anchors_over_roots`, `group_kind_over_roots`, `cut_above_group_over_roots` now describe the roots of the stored scheme (loss-aware + outgroup); `group_stability` ** carries the residual text. |
| `B4_figure_leaves` | `group_kind`, `group_flags`, `assignment_state`, `assignment_cause`, `discovery_source` (empty for a leaf that is not a catalogue copy) |
| `B4_figure_colour_keys` | `group_kind`, `group_flags`, `stability_by_scores`. Existing column `stability` ** carries the residual text. |
| `B4_trees` (one row per subset tree) | `root_set`, `groups_residual`, `copies_in_residual_groups`, `groups_root_stable_not_residual`, `copies_in_groups_not_residual`, `groups_residual_under_core_roots`, `member_sets_residual`, `full_root_set_roots_run`, `full_root_set_distinct_partitions`, `full_root_set_groups_root_stable`, `full_root_set_copies_in_groups`, `full_root_set_copies_unresolved_by_root`, `full_root_set_groups_residual`, `full_root_set_copies_in_residual_groups`. Existing `roots_run`, `groups_root_stable`, `copies_in_groups`, `copies_unresolved_by_root` describe the stored scheme (loss-aware roots); `groups_root_stable` INCLUDES the residual groups. |
| **`B4_root_set_sensitivity` (NEW; one row per subset tree x assigned level)** | `subset_id`, `tree_id`, `level`, `level_is_primary`, `core_root_set`, `core_roots_run`, `core_distinct_partitions`, `core_groups_root_stable`, `core_copies_in_groups`, `core_copies_unresolved_by_root`, `core_groups_residual`, `core_copies_in_residual_groups`, `core_groups_not_residual`, `core_copies_in_groups_not_residual`, `core_groups_residual_under_core_roots`, `core_copies_in_groups_residual_under_core_roots`, `full_root_set`, `full_roots_run`, `full_distinct_partitions`, `full_groups_root_stable`, `full_copies_in_groups`, `full_copies_unresolved_by_root`, `full_groups_residual`, `full_copies_in_residual_groups`, `groups_in_both`, `groups_core_only`, `groups_full_only`, `copies_assigned_core_unresolved_full`, `copies_unresolved_core_assigned_full` |
Unchanged tables: `B4_figure_nodes`, `B4_level_assessability`, `B4_scheme_comparison_at_nodes`, `B4_views` (same columns; their numbers follow the stored scheme).
`B4_run_info_<FAM>.json`: new keys `b4_code`, `gfcgraph_version` (0.7.0), `residual_scope`, `root_set`, `sensitivity_root_set`, `copies_by_assignment_state`, `copies_not_in_tree_by_reason_code`, `primary_level_totals`, `subset_reason_table` (path + md5). A run made with this code has `gfcgraph_version` 0.7.0; an earlier run has no such key.

### 2.3 How a reader marks a residual group
`group_kind == "residual"` (any table), or `assignment_state == "in_residual_group"` (per copy). Never test `group_stability == "stable"` alone on a table written before 2026-12-01: those tables hold residual groups written `stable` (decision 39). The scheme name string is unchanged (`MLREC|<subset>~<md5>|every_root_of_the_ensemble|species_overlap|s80+95`); the root set is in the column `root_set` and in the run info.

### 2.4 Where each per-copy reason comes from (Task 1b; pass-through, no new method)
| State / reason | Recorded by | Read from |
|---|---|---|
| `leaf_excluded_from_assignment`, `excluded_assembly_interval`, `long_spliced_alignment_rule` | catalogue step, `gfcgraph.copies.build_copies` (exclusion BED; rule f) | copy node: `excluded`, `exclusion_names` |
| `no_protein_sequence`, `internal_stop_codon`, `unknown_residues_above_limit`, `low_complexity_sequence`, `fragment_below_length_limit`, `length_outlier_above_limit`, `duplicate_record_of_one_copy`, `membership_rejected`, `subset_*`, `in_no_revised_group` | subset definition step, `gfcgraph.subsets.select_sequences` / `export_subsets` (the step that decides the tree inputs) | `tree_inputs_TRIM_CTL_2026-11-29\subsets\<FAM>_not_in_any_tree.tsv`, column `reasons`, row of the copy's own sequence id |
| the same codes + `isoform_not_chosen`, `no_family_domain_in_annotation`, used only when the subset table has no row for the copy | broad eligibility step of the same run, `gfcgraph.eligibility.tree_eligibility` | in memory (`el` rows of `b2_family_repertoire.run_family`); shown for every copy in `broad_eligibility_reasons` |
| `analysis_not_completed` | this command | the copy is in `<FAM>_subset_leaf_map.tsv` and no `<subset>*.treefile` is in the trees folder |
| `not_recorded` | nobody | see section 7, point 6 |

## 3. Commands
```
cd F:\data\_WL_GFC_SD_closure_2026-11-29\L08_copy_catalogue_hog_graph\code
python -B -W error -m unittest tests.test_b4_residual_rootset -v      # 18 new tests (11 planted cells x 20 replicates)
python -B -W error -m unittest discover -s tests                     # whole suite
python -B gfc_graph.py                                               # self-test
python -B validation\b4_planted_cells.py                             # 200 replicates x 11 cells (separate command, about 8 min) -> RESULTS\planted_cells_B4_2026-12-01\
```

## 4. Tests
New file `tests\test_b4_residual_rootset.py`, 18 tests (117 s on the shared machine; 74 s when it was less busy):
| Class | Tests | Shows |
|---|---|---|
| `TestResidualKindAndRootSet` (7) | synthetic tree with a planted history (`fixtures\synth_reconcile`, truth = 3 hog + 1 residual group) | POS- the planted kinds come back in `levels[..]["kinds"]` and in the stored hog nodes; NEG- the residual group is never written stable in the copies table, the member-set table, the provenance table, the figure leaves and colour keys; NEG- the three other groups keep kind hog and their score word; the stored scheme runs `min_dup_min_loss` + outgroup; `full_root_set` of the call = the scheme the earlier code stored (`roots=DEFAULT_ROOTS`): same groups, same unresolved copies, same number of roots; `sensitivity_roots=None` writes `not_run`; `residual_scope` must be named and never changes membership; a tree without one side of the Gar-Mac split gives `unresolved_after_analysis` / `gar_mac_level_not_assessable` |
| `TestPerCopyState` (4) | pure functions | closed vocabularies; `discovery_source` = the sources of the copy node; POS- every reason text that `eligibility.tree_eligibility` and `subsets.sequence_checks` produce (the texts are produced in the test by those functions) and the texts of the subset tables map to exactly one code, and every code is reachable from a recorded text; NEG- nothing recorded -> `not_recorded`; a text outside the table -> `recorded_reason_without_code` with the text; a tree input without a tree -> `analysis_not_completed`, never unresolved; POS- the subset record goes before the broad one, the catalogue exclusion is named with its interval or rule |
| `TestPlantedCells` (7) | the 11 planted cells x 20 replicates through `b4.process_tree` | section 5 |
Changed expectations in earlier tests: 3 (section 1), each because the stored scheme now has fewer roots or more columns; no earlier test was removed.

Tail of the new tests (`python -B -W error -m unittest tests.test_b4_residual_rootset -v`):
```
(test ids shortened here; full text in D:\_tmp_hog_L08fix_2026-12-01\newtests_v.log)
test_NEG_cell_9_is_returned_as_residual_never_as_stable (...TestPlantedCells...) ... ok
test_NEG_no_POS_cell_has_a_wrong_and_stable_group (...TestPlantedCells...) ... ok
test_POS_cells_1_to_8_and_10_give_the_right_partition_or_are_reported_unresolved (...TestPlantedCells...) ... ok
test_POS_duplications_after_the_split_are_resolved_by_the_loss_aware_roots_and_unresolved_under_the_full_set (...TestPlantedCells...) ... ok
test_all_eleven_cells_were_run_with_every_replicate (...TestPlantedCells...) ... ok
test_fixture_trees_are_the_stream_of_the_L28_control (...TestPlantedCells...) ... ok
test_LIMIT_1_reciprocal_loss_is_a_documented_limitation_of_tree_methods (...TestPlantedCells...) ... ok
test_NEG_a_residual_group_is_never_reported_as_stable_in_any_table (...TestResidualKindAndRootSet...) ... ok
test_stored_scheme_uses_the_loss_aware_roots_and_the_full_root_set_is_a_sensitivity (...TestResidualKindAndRootSet...) ... ok
[9 more: ok]
----------------------------------------------------------------------
Ran 18 tests in 117.249s

OK
```
**Whole L08 suite** (`python -B -W error -m unittest discover -s tests`; 243 tests before this work: `Ran 243 tests in 63.801s  OK`, log `D:\_tmp_hog_L08fix_2026-12-01\suite_before.log`):
```
............................................................... (261 characters, all '.')
----------------------------------------------------------------------
Ran 261 tests in 159.056s

OK
```
`python -B gfc_graph.py`: `SELF-TEST PASSED`. Logs: `D:\_tmp_hog_L08fix_2026-12-01\suite_final.log`, `selftest_final.log`. Files changed against the copies of before (md5): `D:\_tmp_hog_L08fix_2026-12-01\MD5_changed.txt`.
The time of the suite rose from 64 s to 159 s: about 75-120 s are the planted cells (220 trees), the rest is the load of the shared machine at the time of the run (the same suite took 64-238 s in earlier receipts; a run of this suite one hour earlier, same tests, took 386 s).
Order of the final runs {execution version}: the 200-replicate planted run, the smoke run and a first whole-suite run (261 tests OK in 386 s) were made on the final code. After them ONE comment line of `gfcgraph\b4.py` was corrected (the sentence beside `RESIDUAL_SCOPE`: "0.6 of the replicates" -> "11 of 20 replicates ..."; no statement of code changed), and the whole suite and the self-test were run again: that is the tail pasted above. The md5 of `b4.py` in `MD5_changed.txt` is the file after that comment.

## 5. Planted cells (synthetic known-answer trees; called / tested per cell, each POS- cell judged alone)
Trees: builder and replicate stream of the L28 control (seed 20261130 + first cell of the blocks 1-6 and 7-11; taxon drop 0.25; supports 100/100 unless the cell says 50/60), rewritten in `validation\b4_planted_cells.py`. **Check of the rewrite: with 200 replicates the full-root-set rows and the loss-aware rows without the kind reproduce every value of `L28_B4_group_assignment_planted_control_2026-11-30.tsv` (right, wrong-and-stable, unresolved, distribution of groups returned; 22 rows, 0 differences).**
Path tested: catalogue copies built from the Gar / Mac leaves -> `import_tree` -> `b4.process_tree` (stored scheme and sensitivity in one call). Verdicts: RIGHT = groups equal the expected partition, none residual; RESIDUAL = a group returned with kind residual, no wrong-and-stable group; WRONG-AND-STABLE = a group that is NOT residual mixes two expected groups, or one expected group is split; UNRESOLVED = no wrong group, some copies `unresolved_by_root`.

**Separate command, 200 replicates per cell** (`python -B validation\b4_planted_cells.py`; 951 s on the shared machine, projected 476 s; table `RESULTS\planted_cells_B4_2026-12-01\B4_planted_cells_reps200_core_roots_2026-12-01.tsv`, replicates beside it):
| Cell (expected partition) | Stored scheme (loss-aware roots, kind carried): right called / tested | returned as residual | unresolved by root | wrong-and-stable | Verdict | Full root set (sensitivity, as stored before): right / unresolved / wrong-and-stable |
|---|---|---|---|---|---|---|
| POS- B4-1 before the split, both paralogues in both species ({G1,M1} {G2,M2}) | 186 / 200 = 0.93 | 0 | 14 (0.07) | 0 | pass | 0.93 / 0.07 / 0 |
| POS- B4-2 after the split, Gar lineage N13 ({G1,G2,M}) | 200 / 200 = 1.00 | 0 | 0 | 0 | pass | 0.00 / 1.00 / 0 |
| POS- B4-3 after the split, Gar tip ({G1,G2,M}) | 200 / 200 = 1.00 | 0 | 0 | 0 | pass | 0.00 / 1.00 / 0 |
| POS- B4-4 after the split, Mac tip ({G,M1,M2}) | 200 / 200 = 1.00 | 0 | 0 | 0 | pass | 0.00 / 1.00 / 0 |
| POS- B4-5 above the panel root ({G1,M1} {G2,M2}) | 200 / 200 = 1.00 | 0 | 0 | 0 | pass | 1.00 / 0 / 0 |
| POS- B4-6 before the split, Mac lost from paralogue 2 ({G1,M1} {G2}) | 193 / 200 = 0.965 | 0 | 7 (0.035) | 0 | pass | 0.70 / 0.30 / 0 |
| POS- B4-7 before the split, 20 % of other branches under the support rule ({G1,M1} {G2,M2}) | 191 / 200 = 0.955 | 0 | 9 (0.045) | 0 | pass | 0.955 / 0.045 / 0 |
| POS- B4-8 after the split N13, planted node under the support rule ({G1,G2,M}) | 200 / 200 = 1.00 | 0 | 0 | 0 | pass | 0.00 / 1.00 / 0 |
| POS- B4-9 before the split, planted node under the support rule (truth two groups) | 0 / 200 | **200 / 200 = 1.00** | 0 | **0** | pass: returned as residual, not stable (all 800 copies `in_residual_group`) | 0.00 / 1.00 / 0 |
| POS- B4-10 before the split, Gar lost from paralogue 2 ({G1,M1} {M2}) | 184 / 200 = 0.92 | 0 | 16 (0.08) | 0 | pass | 0.91 / 0.09 / 0 |
| known limitation LIMIT-1 reciprocal loss (truth {M1} {G2}) | 0 / 200 | 0 | 0 | 200 / 200 = 1.00 | limitation of tree methods (section 7, point 1): one group of two copies, kind hog | 0.00 / 1.00 / 0 |
Wrong-and-stable is 0 of 200 in every POS- cell (criterion <= 0.05). The same groups WITHOUT the kind (the root-set change alone) give wrong-and-stable 200 / 200 in B4-9: this is finding 2 of the change request, and the reason both parts were made together. The replicates that are not right in B4-1, B4-6, B4-7 and B4-10 are unresolved by root (the roots of the stored scheme give different groups; which roots, per replicate, was not broken down); none is wrong.
Dispersion: fixed-seed runs, one run each; binomial 95 % interval (Wilson) of the lowest POS- value 184 / 200 = 0.87-0.95; of 0 / 200 wrong-and-stable = 0-0.019.

**Unit suite, 20 replicates per cell** (the first 20 trees of each cell of the 200-replicate stream; pinned): right 19, 20, 20, 20, 20, 19, 19, 20 of 20 for B4-1..B4-8, 17 of 20 for B4-10 (the others unresolved by root); B4-9 residual 20 of 20; LIMIT-1 one group 20 of 20; wrong-and-stable 0 of 20 in every POS- cell.
**Scope `any_reading`, 20 replicates** (`python -B validation\b4_planted_cells.py --reps 20 --residual-scope any_reading`; table beside the others): every cell as above except **B4-7: right 8 / 20 = 0.40, returned as residual 11 / 20, unresolved 1 / 20, wrong-and-stable 0**. No wrong claim, and the criterion "right >= 0.80" is not met: this is why `core_roots` is the default (section 9, point 2).

## 6. Smoke run on the real test trees (TEST folder, NOT of record)
Command: `python -B validation\b4_rebuilt_trees.py --trees-dir D:\_WL_tree_rebuild_TRIM_CTL_2026-11-29\b4_trees --label TEST_SMOKE_L08fix_2026-12-01 --model-reports-dir D:\_WL_tree_rebuild_TRIM_CTL_2026-11-29\galaxy_runs` (the 33 staged 17-taxon T1 subset trees: TRIM 15, C-type lectin 18; exit 0; TRIM 575 s, CTL 378 s on the shared machine; an earlier run of the same work took 303 s and 223 s, the earlier code 346 s and 482 s in `b4_check_T1_17.log`: the time depends on the load).
Folder: `RESULTS\rebuilt_trees_TRIM_CTL_2026-11-29\TEST_SMOKE_L08fix_2026-12-01\` (and `TEST_SMOKE_L08fix_sample_2026-12-01\`, 3 small TRIM trees, 12 s). The label has the prefix `TEST_` because the figure lane's finder takes any other new folder as its run (section 8) {reader convention}.

**Primary level N12 (Gar-Mac ancestor), both families together** (table `B4_root_set_sensitivity_<FAM>.tsv`, rows `level_is_primary = yes`; per family in `B4_run_info_<FAM>.json`, key `primary_level_totals`):
| | Root-stable groups | Copies in them | Copies unresolved by root | Residual groups (copies) | Groups not residual (copies) |
|---|---|---|---|---|---|
| Earlier numbers, full root set, counted by L28 on every Gar / Mac leaf (`L28_B4_residual_groups_real_test_trees_2026-11-30.tsv`) | 168 | 441 | 102 | 34 (195) | 134 (246) |
| **This run, full root set (sensitivity columns), catalogue copies** | 167 | 436 | 100 | 34 (194) | 133 (242) |
| Change request's prediction, loss-aware roots, counted by L28 on every Gar / Mac leaf | 191 | 513 | 30 | 42 (235) | 149 (278) |
| **This run, stored scheme (loss-aware roots), catalogue copies** | **189** | **506** | **30** | **42 (234)** | **147 (272)** |
| by family, stored scheme: TRIM | 99 | 284 | 7 | 19 (146) | 80 (138) |
| by family, stored scheme: C-type lectin | 90 | 222 | 23 | 23 (88) | 67 (134) |
| by family, full root set: TRIM / C-type lectin | 93 / 74 | 266 / 170 | 25 / 75 | 20 (140) / 14 (54) | |
- **The difference from the L28 counts (168 vs 167, 191 vs 189 groups; 441 vs 436, 513 vs 506 copies; 102 vs 100 unresolved) has one cause {definition}:** L28 counts every Gar / Mac LEAF of a tree; B4 counts leaves mapped to a catalogue copy. 7 Gar / Mac leaves of these trees are panel proteins that are in no candidate table and have no copy node (TRIM_S01 1, TRIM_S10 2, TRIM_S14 2, CTL_S01 1, CTL_S10 1; section 7, point 7). Subset by subset the two counts are equal in 28 of 33 subsets and differ only in these five, by exactly these leaves (script `D:\_tmp_hog_L08fix_2026-12-01\smoke_numbers.py` and the comparison in this worker's log).
- **The full-root-set columns reproduce the earlier code exactly:** `state_full_root_set` / `group_full_root_set` of this run = `state` / `group` of `L14_CHECK_T1_17taxa_2026-12-01` (earlier code, same trees) for 536 of 536 leaf copies; its totals (TRIM 93 groups / 266 copies, 20 residual; CTL 74 / 170, 14 residual) are the ones quoted in the handoff.
- What moved for the 536 leaf copies (earlier stored scheme -> this run): 266 + 170 assigned stay assigned (190 of them are now in a residual group: TRIM 136, CTL 54); 70 copies unresolved by root are now assigned (TRIM 18, CTL 52; 44 of them in a residual group); 30 stay unresolved by root; no copy went from assigned to unresolved. Of the copies written `stable` before, 166 are now written `residual: may hold > 1 ancestral gene` (TRIM 117, CTL 49).
- **Residual scope, counted on this run:** 42 stored groups are residual under the core roots (kind residual). 14 more stored groups keep kind hog / singleton with a caution flag: 8 are residual only in a reading of the sensitivity roots (TRIM 4, CTL 4; 16 copies), 6 only in another stability configuration (TRIM 3, CTL 3; 13 copies); all 14 have `group_stability = stable`. Under `residual_scope = any_reading` they would be residual too: 56 groups (263 copies), as the first smoke run of this worker gave (TRIM 26 groups / 155 copies, CTL 30 / 108).
- Deepest level N0: stored groups TRIM 12 (3 residual), CTL 17 (7 residual).
- Never stable: rows of residual groups carrying the word stable / conditional / unstable in `group_stability`, `state` or `stability`: 0 in the 7 tables of both families (146 + 88 copy rows, 19 + 23 colour keys, 22 + 30 provenance rows, 32 + 43 member sets).
- Provenance: 111 + 107 rows, `consistency = ok` in all.
- Backward compatibility: in the 22 tables that existed before (11 per family), the old columns are the first columns, same names, same order; the new columns follow.

**Per-copy state, every catalogue copy** (`B4_copy_states_<FAM>.tsv`; TRIM 861 rows, C-type lectin 1,850 = the rows of `B4_end_to_end`):
| assignment_state | TRIM | C-type lectin |
|---|---|---|
| assigned_root_stable_group | 138 | 134 |
| in_residual_group | 146 | 88 |
| unresolved_after_analysis (all `unresolved_by_root`) | 7 | 23 |
| leaf_excluded_from_assignment | 0 | 0 |
| not_in_tree | 486 | 1,491 |
| analysis_not_completed (tree input, no tree file in this trees folder: the priority-2 subsets, 44 TRIM and 60 CTL subsets) | 84 | 114 |
| states outside the vocabulary / `not_recorded` / recorded text without a code / not_in_tree with an empty reason | 0 / 0 / 0 / 0 | 0 / 0 / 0 / 0 |
Copies in no tree carrying each reason code (a copy can carry two): TRIM: no_protein_sequence 415, fragment_below_length_limit 30, long_spliced_alignment_rule 21, subset_below_minimum_tree_size 12, subset_without_supported_candidate_or_family_domain 10, in_no_revised_group 8, length_outlier_above_limit 2, excluded_assembly_interval 1. C-type lectin: no_protein_sequence 1,277, long_spliced_alignment_rule 90, subset_without_supported_candidate_or_family_domain 69, fragment_below_length_limit 40, length_outlier_above_limit 19, in_no_revised_group 16, excluded_assembly_interval 15, subset_below_minimum_tree_size 8, membership_rejected 1.
Recording step of the reason: subset definition table 464 (TRIM) and 1,385 (CTL) copies; catalogue exclusion 22 and 104; broad eligibility of the run 0 and 2.
`discovery_source` is filled for every copy (0 empty); most frequent values: TRIM lifton 270, wl06_h1 262, braker3;lifton 191, candidate 95; C-type lectin candidate 657, wl06_h1 548, lifton 290, braker3;lifton 240.
For the small TRIM figure of the author's critique: "not in a tree: sequence not eligible" can now be drawn with the recorded code (in this run mostly `no_protein_sequence`, with the copy class beside it in `reason_recorded_text` / `copy_class`, and `fragment_below_length_limit`), and "assignment pending" splits into `analysis_not_completed` (no tree yet) and `unresolved_after_analysis` (tree read, roots disagree).

## 7. Limitations
1. **LIMIT-1, reciprocal loss (limitation of tree methods, not fixed).** When each paralogue of a duplication older than the Gar-Mac split survives on one side only, the gene tree is a speciation pattern (one Gar copy, one Mac copy, no duplication node). The method returns ONE group of both copies, kind `hog`, no flag (200 of 200 replicates under the loss-aware roots; under the full root set the pair was unresolved by root, which hid the case without seeing it). No tree-based method can see this; only position (the two copies at non-corresponding loci) could raise the question. A group of one Gar and one Mac copy is therefore "one group in the gene tree", not proof of one ancestral gene. Test that pins it: `TestPlantedCells.test_LIMIT_1_reciprocal_loss_is_a_documented_limitation_of_tree_methods`.
2. **Residual is a caution, not a count.** A residual group says "one or more ancestral genes"; it does not say how many. The copies stay together in one group id.
3. **Scope of the residual kind.** By default only readings under the core roots make a group residual. Groups residual only under a sensitivity root or only in another configuration keep kind hog / singleton and carry a flag (counts in section 6). Whether they should be drawn as residual is a decision (section 9, point 2).
4. **Planted control = synthetic trees with the true topology** (17-taxon species tree, random taxon loss 0.25, supports 100/100 or 50/60). It tests the assignment logic, not tree error, long-branch effects, gene conversion or wrong species-tree nodes. 20 replicates per cell in the unit suite, 200 in the separate command; both are fixed-seed runs.
5. **Loss-aware roots are a parsimony choice.** With unequal loss between lineages the fewest-loss root can be the wrong one; the full-root-set columns show where the two root sets disagree, they do not say which is right.
6. **Reasons that the pipeline does not record** (they come out as `not_recorded`, or are not asked at all):
   - a tree input (row of `<FAM>_subset_leaf_map.tsv`) that is absent from the delivered tree file: the tree lane (L14) does not report dropped leaves to L08. Recording to add: a per-subset list "leaf id, reason" written by the tree driver beside the tree file, read by `b4_rebuilt_trees.run_family`. On the 33 test trees no such leaf exists (leaves in tree = leaves expected for every subset).
   - WHY an annotated protein-coding gene has no protein in the panel set (`no_protein_sequence` with `copy_class` = annotated protein-coding): `b2_family_repertoire.run_family` records only "no protein in the panel"; the cause (not in the LiftOn protein-coding set used for the panel, frameshift, partial model) is not recorded. Recording to add: where `protein_ids.cut.tsv` is cut (`validation\cut_family_fixtures.py`), one column with the reason the panel builder gave.
   - the meaning of the W38 route letters (Ra-Re) in `discovery_records`: passed through verbatim; their definitions are in the W38 method card, not in any table L08 reads. Recording to add: a route table (letter, method) beside the candidate table, so that a reader can print "miniprot genomic search" etc.
   - which reference protein / domain made a WL06 H1 or L13 candidate row: not in the cut candidate tables.
   The author's proposed categories "incompatible domain architecture" and "insufficient alignable sequence" have no recording step in the pipeline (no step tests them), so no copy can carry them; "disrupted coding sequence / pseudogene" is recorded only as `no_protein_sequence` with `copy_class = pseudogene record`, or as `internal_stop_codon`.
7. **Gar / Mac leaves that are not catalogue copies.** 13 Gar / Mac tree inputs (TRIM 9, C-type lectin 4; 7 of them in the 33 test trees) are panel proteins of member orthogroups that are in no candidate table (receipt F-C03, addendum 5, E3 point 3). They are leaves of the trees, they have no copy node, so they get no group, no row in `B4_copies` / `B4_copy_states`, and are written `not a catalogue copy` in `B4_figure_leaves`. This is the cause of the difference from the L28 counts (section 6) {definition}. Whether they enter the catalogue is a catalogue-freeze decision; not changed here.
8. **The subset reason table is read from disk** (`<FAM>_not_in_any_tree.tsv`, written by `b5_og_network_subsets.py` before the long-alignment rule of 1 Dec) {data version}: copies that exist only since that rule (the long rows) are not in it and take their reason from the catalogue (`long_spliced_alignment_rule`). After a rerun of b5 the table and the catalogue are of the same date.
9. **Views** (`B4_views`: conservative / inclusive counts) count the copies of residual groups like any other group; no view filter on `group_kind` was added.
10. Cost: the command runs the stored scheme and the sensitivity set. Its wall time on the 33 test trees was 526 s and 954 s in two runs of this worker and 828 s for the earlier code in the L14 check log: the machine is shared, so these times do not rank the two codes.

## 8. Command of the run of record (for the next worker; after the independent verifier)
```
cd F:\data\_WL_GFC_SD_closure_2026-11-29\L08_copy_catalogue_hog_graph\code
python -B validation\b4_rebuilt_trees.py --trees-dir D:\_WL_tree_rebuild_TRIM_CTL_2026-11-29\b4_trees        --label <RECORD label, e.g. L14_RECORD_T1_17taxa_2026-12-02> --model-reports-dir D:\_WL_tree_rebuild_TRIM_CTL_2026-11-29\galaxy_runs
python -B validation\b4_rebuilt_trees.py --trees-dir D:\_WL_tree_rebuild_TRIM_CTL_2026-11-29\b4_trees_T2     --label <RECORD label T2>     --model-reports-dir D:\_WL_tree_rebuild_TRIM_CTL_2026-11-29\galaxy_runs
python -B validation\b4_rebuilt_trees.py --trees-dir D:\_WL_tree_rebuild_TRIM_CTL_2026-11-29\b4_trees_13taxa --label <RECORD label 13taxa> --model-reports-dir D:\_WL_tree_rebuild_TRIM_CTL_2026-11-29\galaxy_runs
```
(the command of `L14_tree_rebuild_TRIM_CTL\RESUME_STATE.md`, unchanged; both families per call, `--family TRIM|CTL` for one). Check of a run made with this code: `B4_run_info_<FAM>.json` has `gfcgraph_version` 0.7.0 and `residual_scope` core_roots; `B4_copy_states_<FAM>.tsv` and `B4_root_set_sensitivity_<FAM>.tsv` exist; `B4_copies_<FAM>.tsv` has the column `group_kind`. Read first: `B4_level_assessability`, then `B4_root_set_sensitivity` (primary level rows), then `B4_copy_states`.
Caution for the label: the figure lane (L22 `fc10\data.py::assignment_runs`) takes the newest folder whose name does not start with a test prefix (`B4fix_`, `L14_diag_`, `TEST_`, `rebuilt_L14_partial_local`) as its run; the folders named in its `NEVER_OF_RECORD` list are refused. A new label is taken at once. That is why the smoke folder of this receipt is named `TEST_SMOKE_L08fix_2026-12-01` and not `SMOKE_L08fix_2026-12-01` as the brief said {reader convention}.
Then, as in the handoff: L14 summaries (`l14_24_hog_summary.py`, `l14_27_residual_check.py`: it imports `B4.DEFAULT_ROOTS`, which still is the full root set), L18 `python code\l18_main.py`, L28 `l28_run.py --record`, L22.

## 9. Open (decisions and follow-ups; none taken here)
1. **`settings.py` `r3_root_rule`** still words the author's rule of 29 Nov ("all duplication-minimising roots, ties retained; loss-aware, midpoint and informative-outgroup roots as sensitivity"). The stored scheme now follows coordinator decisions 33 / 39 (loss-aware primary, full set beside). The settings text was not edited (an author decision record; the change request itself says "Author decision needed"). The root set actually used is written in every scheme (`root_set`) and run info.
2. **Residual scope**: `core_roots` (default, as the change request's expected results require) or `any_reading` (more groups residual; fails the right >= 0.80 criterion on B4-7 in the 20-replicate run, section 5). One constant: `gfcgraph\b4.py::RESIDUAL_SCOPE`.
3. **Scheme name**: the string still says `every_root_of_the_ensemble`; schemes of earlier runs (full root set) and of new runs (loss-aware) of the same tree have the SAME name {execution version}. Told apart by `root_set` / `gfcgraph_version`. Renaming the token would be cleaner and would change every scheme id that readers have stored (L22 label registry); not done.
4. Gar / Mac leaves that are not catalogue copies (section 7, point 7).
5. Recording steps to add for the reasons of section 7, point 6.
6. A copy in a residual group keeps `state = assigned` (old vocabulary kept for the readers). A reader that only reads `state` still sees it as assigned: L22, L14 `l14_24_hog_summary.py` (`copy_states`, `copies_by_group_stability`) and L28 should read `group_kind` / `assignment_state`.
7. `reconcile.assign_hogs` and `root_sensitivity` (one stored root; not used by B4) are unchanged.
8. Not started, as the handoff says: catalogue freeze, F-C06 (T = M + U + D + R), F-C08 (HOG markers).

## 10. Where a provisional result could be read as supported
- Every count of sections 5-6 on real trees is from TEST folders on test trees and an unfrozen catalogue: no number of this receipt is a family result, and `TEST_SMOKE_L08fix_2026-12-01` is not a run of record.
- `assigned_root_stable_group` means "the member set is identical under every loss-aware root and no unresolved duplication at or above the Gar-Mac ancestor lies inside under those roots". It does NOT mean one ancestral gene was shown: (a) reciprocal loss (LIMIT-1) returns such a group; (b) groups with the flags `residual_under_sensitivity_roots` or `residual_in_other_configuration` are in this state; (c) the topology / panel / repertoire scores can still be `conditional` or `unstable` (`group_stability`).
- `stable` in `group_stability` is a score word (every dimension >= 0.95, PROPOSAL cut-offs), now with the root dimension measured over the loss-aware roots only: a group can be `stable` and not root-stable under the full root set (`root_stable_under_full_root_set = no`).
- The planted control passing does not validate the real trees (synthetic, true topology).
- `reason_code` repeats what a pipeline step wrote under PROPOSAL eligibility constants (0.5 x / 1.8 x median length ...): a code such as `fragment_below_length_limit` is "shorter than the rule", not a statement that the gene is a fragment.
- `analysis_not_completed` is a temporary state of this run (no tree file for the subset), not a biological class; `not_in_tree` copies were never tested for group membership (not an absence).
- `discovery_source` says which evidence sources the catalogue merged into the copy, not that the copy was validated.

## 11. What an independent verifier should attack first
1. `group_kind_over` / `kind_of` in `gfcgraph\b4.py`: can a stored group be residual in a core-root reading and come out as hog? (e.g. a copy with two leaves; a group whose member set is whole in some core readings only: impossible by `_core`, check it.) Recount the residual groups of one real subset by hand from `reconcile.Rooted.hogs` (as `L28 code\l28_b4_residual_check.py` does) and compare with `B4_group_provenance.kind_under_core_roots`.
2. A residual group reported with a stability word anywhere: grep every table of `TEST_SMOKE_L08fix_2026-12-01` for rows with `group_kind = residual` and `stable` / `conditional` / `unstable` in `group_stability`, `state` (stability groups) or `stability` (colour keys).
3. The planted builder against L28: `python -B validation\b4_planted_cells.py` prints `differences_from_the_L28_table` (must be empty); then change the seed and see whether any POS- cell gets a wrong-and-stable group.
4. The default `residual_scope = core_roots`: is a group that is residual only under a sensitivity root a case the author would want flagged as residual? Numbers in section 6.
5. `state_outside_trees`: precedence of the recorded sources (subset table before broad eligibility); a copy whose own sequence id has no row in `<FAM>_not_in_any_tree.tsv`; the `split_reasons` parser on texts with `;` inside parentheses.
6. Backward compatibility: run the L22 tests (`L22_FC10_microsynteny_hog_glyphs\code\tests`) and `l14_24_hog_summary.py` against the smoke folder (read-only for them).
7. `full_root_set` = the scheme the earlier code stored: `state_full_root_set` / `group_full_root_set` of the smoke folder against `state` / `group` of `L14_CHECK_T1_17taxa_2026-12-01` (0 of 536 copies differ in this worker's check).


## 12. Work-control entries (plain lines; not applied: `apply_receipts.py` and `build_work_control.py` were not run; no new item id was created)
item_id: HOG.FC03.I093
status: TESTED
code_ref: code\gfcgraph\b4.py::process_tree; code\gfcgraph\b4.py::group_kind_over; code\gfcgraph\stability.py::configurations_from_trees; code\validation\b4_rebuilt_trees.py::run_family
test_ref: code\tests\test_b4_residual_rootset.py::TestResidualKindAndRootSet; code\tests\test_b4_residual_rootset.py::TestPlantedCells
result_ref: F:\data\_WL_GFC_SD_closure_2026-11-29\L08_copy_catalogue_hog_graph\RESULTS\planted_cells_B4_2026-12-01\B4_planted_cells_reps200_core_roots_2026-12-01.tsv
evidence_kind: synthetic planted control + real_bounded (TEST folder TEST_SMOKE_L08fix_2026-12-01 on the 33 staged test trees, unfrozen catalogue)
limitation: not a run of record; reciprocal loss (LIMIT-1) returns one unflagged group; residual scope core_roots is a default to be confirmed

item_id: HOG.FC03.I082
status: TESTED
code_ref: code\gfcgraph\b4.py::process_tree (kind and flags of reconcile.Rooted.hogs stored on the hog nodes of the root-stable scheme)
test_ref: code\tests\test_b4_residual_rootset.py::TestResidualKindAndRootSet.test_POS_planted_kinds_come_back_in_the_stored_scheme
result_ref: F:\data\_WL_GFC_SD_closure_2026-11-29\L08_copy_catalogue_hog_graph\RESULTS\rebuilt_trees_TRIM_CTL_2026-11-29\TEST_SMOKE_L08fix_2026-12-01\B4_group_provenance_TRIM.tsv
evidence_kind: real_bounded
limitation: as above

item_id: HOG.AUTH.I011
status: TESTED
code_ref: code\gfcgraph\b4.py::CORE_ROOTS; code\gfcgraph\b4.py::SENSITIVITY_ROOTS
test_ref: code\tests\test_b4_residual_rootset.py::TestResidualKindAndRootSet.test_stored_scheme_uses_the_loss_aware_roots_and_the_full_root_set_is_a_sensitivity
result_ref: F:\data\_WL_GFC_SD_closure_2026-11-29\L08_copy_catalogue_hog_graph\RESULTS\rebuilt_trees_TRIM_CTL_2026-11-29\TEST_SMOKE_L08fix_2026-12-01\B4_root_set_sensitivity_CTL.tsv
evidence_kind: real_bounded
limitation: the stored scheme follows coordinator decisions 33 / 39 (loss-aware roots primary, full root set beside); the item's wording (author, 29 Nov) has the fewest-duplication roots as the ensemble and the loss-aware roots as sensitivity: settings.r3_root_rule not edited, author confirmation open

proposed_item: per-copy assignment state of B4 for every catalogue copy (closed vocabulary assignment_state / assignment_cause; reason_code from the reasons recorded by the catalogue, subset and eligibility steps, not_recorded otherwise; discovery_source passed through from the catalogue); table B4_copy_states_<FAM>.tsv (author input of 1 Dec, section D points 2-4)
proposed_item_status: TESTED
proposed_item_code_ref: code\gfcgraph\b4.py::state_outside_trees; code\gfcgraph\b4.py::assignment_state; code\validation\b4_rebuilt_trees.py::run_family
proposed_item_test_ref: code\tests\test_b4_residual_rootset.py::TestPerCopyState
proposed_item_result_ref: F:\data\_WL_GFC_SD_closure_2026-11-29\L08_copy_catalogue_hog_graph\RESULTS\rebuilt_trees_TRIM_CTL_2026-11-29\TEST_SMOKE_L08fix_2026-12-01\B4_copy_states_TRIM.tsv
proposed_item_evidence_kind: real_bounded
proposed_item_note: not registered; to be given an id by the coordinator; lane items in ITEMS_L08_B4_fix_2026-12-01.tsv (L08FIX.I01-I14)
