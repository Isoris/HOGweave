# Receipt L08 fix round after the independent verifier (gfcgraph 0.7.0 -> 0.7.1), 2026-12-01

The ONE bounded fix round asked by the coordinator. Read: `VERIFY_L08_B4_fix_2026-12-01\VERIFY_REPORT_L08_B4_fix_2026-12-01.md` (F1-F9, N1; no
wrong-and-stable defect found) and decisions H1 / H7 of `COORDINATOR_DECISIONS_HOGweave_chat_2026-12-01.md`. Code + tests only; **no run
of record**. Real-tree numbers come from a TEST folder on the 33 staged test trees and an unfrozen catalogue (method check, not family
counts). Planted trees are synthetic. Base receipt (0.7.0): `RECEIPT_L08_B4_residual_rootset_2026-12-01.md`; where the two differ, this
one is current. Copies of the 0.7.0 files: `D:\_tmp_hog_L08fix_2026-12-01\before_fixround\`.

## 1. One row per finding
| Finding | State | What was done (file :: function) | Evidence |
|---|---|---|---|
| F1 residual scope (decision H1) | FIXED, TESTED | New scope `core_roots_all_configs` = residual in a loss-aware reading of the tree as delivered OR of another configuration (taxon panel, tree type, repertoire; all run under the core roots). It is the DEFAULT (`gfcgraph\b4.py :: RESIDUAL_SCOPE`). `core_roots` and `any_reading` stay selectable (`process_tree(residual_scope=...)`). Sensitivity roots never change the kind under the default: flag `residual_under_sensitivity_roots` + sensitivity table, as before. Every stored group carries its verdict under all three scopes (`levels[L]["kinds"][S]["residual_by_scope"]`). New table `B4_residual_scopes_<FAM>.tsv`. | section 3: 48 / 247, 42 / 234, 56 / 263 as expected; `TestFixRound_0_7_1.test_default_scope_...` |
| F2 decision-39 interim groups | ANSWERED (section 4) | The three groups are residual under no loss-aware reading of any configuration; they keep kind hog / singleton with the flag `residual_under_sensitivity_roots`. | section 4 |
| F3 same scheme id for two root sets | FIXED, TESTED | Scheme id = `<prefix>\|<tree>~<md5>\|<root set>\|species_overlap\|s<support>\|residual_<scope>\|gfcgraph_<version>`, e.g. `MLREC\|TRIM_S06~7c408aa8\|every_loss_aware_root\|species_overlap\|s80+95\|residual_core_roots_all_configs\|gfcgraph_0.7.1` (`+outgroup` after the root set when the outgroup root is applied). Written in every table that has a scheme column and in run info (`scheme_id_format`). New `gfcgraph\runcheck.py :: assert_run_compatible(run_dir, min_version="0.7.1", require=("group_kind", "assignment_state"), same_as=None)`, `run_info`, `RunIncompatible` (exported by `gfcgraph`). Version 0.7.1 in `gfcgraph\version.py`. | scheme strings shared between the 0.7.0 and the 0.7.1 smoke folders: 0; `test_scheme_id_...`, `test_assert_run_compatible` |
| F4 downstream readers recount with the full root set | PATCHED (3 files of other lanes, backup beside each, section 6) | `L14 l14_27_residual_check.py`: with a 0.7.x run folder as 2nd argument it reads the residual groups from the stored tables; otherwise the earlier recount with a printed warning. `L28 l28_lib.py`: `b4_run_version`, `stored_group_kinds` (stored kinds, warning for an old run), `Context.group_kind`; `root_specs` unchanged in value, prints once that it is the sensitivity set. `L14 l14_24_hog_summary.py`: refuses folders of different version / root set / scope unless `--force`; residual counted apart. | section 6 (each patch run on a copy; L14 RESULTS not written) |
| F5 two rules inside B4_stability_groups | FIXED, TESTED | Stored and non-stored member sets use the same scope (`b4.py :: process_tree`, block "the SAME scope for stored and non-stored member sets"). A non-stored set that is residual only outside the scope gets the flag `residual_outside_the_scope` and no residual kind. | smoke: stored sets with `residual_in_other_configuration` that are not kind residual: 0 (were 6); `test_same_rule_for_stored_and_non_stored_member_sets` |
| F6 a reader of `state` alone | FIXED, TESTED | `state` untouched. New column `state_with_kind` (B4_copies, B4_figure_leaves), `group_state_with_kind` (B4_end_to_end, B4_copy_states); `group_kind` in `B4_views`; table comments say which column to use; `B4_trees` and run info give the residual groups apart; `l14_24` split. | section 5; smoke: 150 + 97 copies read "assigned: residual group (may hold > 1 ancestral gene)"; views rows on residual groups TRIM 78 of 308, CTL 95 of 292, all marked |
| F7 `group_N0` without a kind | FIXED, TESTED | `group_<level>_kind` beside every `group_<level>` (`group_N0_kind` in B4_copies, B4_end_to_end, B4_copy_states). | smoke: copies whose N0 group is residual: TRIM 19, CTL 79 |
| F8 on-disk candidates table older than the run {data version} | DOCUMENTED, not fixed here | `tree_inputs_TRIM_CTL_2026-11-29\<FAM>_candidates.tsv` and the subset tables were written before the long-alignment rule of 1 Dec: 9 TRIM + 60 CTL rows of `B4_copy_states` are not rows of that table, 1 CTL row is gone, and Gar:LOC128508791 reads `candidate;lifton` there and `lifton` in the run. Fix = rerun `b2_family_repertoire.py` and `b5_og_network_subsets.py` before the run of record (section 8). Not run here (10 + 27 min, and it rewrites the tree-input tables: the coordinator's go). | verifier `P6b_stdout.txt` |
| F9 meaning of `discovery_source` | DOCUMENTED (schema + table comment), nothing renamed | `discovery_source` = annotation EVIDENCE of the catalogue row (lifton / braker3 / lifton_pseudogene / candidate / wl06_h1; miniprot in a production build), not the recovery method: `braker3;lifton` does not mean "found by BRAKER3". A recovery-route column needs a route table that does not exist yet. | comment of `B4_copy_states`; section 5 |
| N1 LIMIT-1 caveat | DONE | `b4.ONE_TO_ONE_NOTE` printed by the command with the count of 1 Gar + 1 Mac groups, written in run info (`note_one_gar_one_mac_groups`, `groups_one_gar_one_mac_not_residual`), in the comment of `B4_copies`, in `B4_trees` (column) and in the `l14_24` summary. In the list of section 9. | smoke: 63 such groups (TRIM 34, CTL 29) |

## 2. Files changed in this round
L08 `code\`: `gfcgraph\b4.py` (RESIDUAL_SCOPES / RESIDUAL_SCOPE, ONE_TO_ONE_NOTE, `state_with_kind`, `root_set_token`, `process_tree`, `figure_tables`), `gfcgraph\version.py` (new), `gfcgraph\runcheck.py` (new), `gfcgraph\__init__.py` (exports, 0.7.1), `validation\b4_rebuilt_trees.py` (`run_family`, `__main__`), `tests\test_b4.py` (1 expectation: 2 more columns), `tests\test_b4_residual_rootset.py` (1 expectation: default scope; new class `TestFixRound_0_7_1`, 5 tests).
Other lanes (allowed by the brief; backup `<file>.bak_before_L08_fixround_2026-12-01` beside each): `L14_tree_rebuild_TRIM_CTL\code\l14_27_residual_check.py`, `L14_tree_rebuild_TRIM_CTL\code\l14_24_hog_summary.py`, `L28_duplication_age_bracketed\code\l28_lib.py`. The brief says "these two files" and names three; all three named files were patched, nothing else.
Not changed: `reconcile.py`, `stability.py`, the catalogue, eligibility, subsets, the command line.

## 3. Residual groups / copies under the three scopes (smoke on the 33 real test trees; NOT of record)
Folder `RESULTS\rebuilt_trees_TRIM_CTL_2026-11-29\TEST_SMOKE_L08fixround_2026-12-01\` (new TEST_ folder; exit 0; TRIM 347.9 s, CTL 199.5 s on the shared machine; a first run of the same folder took 381.7 s and 226.6 s). Table `B4_residual_scopes_<FAM>.tsv` (first three rows = family totals, then one row per subset and scope).
| Scope (primary level N12; 189 root-stable groups, 506 copies, 30 copies unresolved by root under every scope) | TRIM groups / copies | C-type lectin groups / copies | Both | Expected |
|---|---|---|---|---|
| `core_roots` (0.7.0 default) | 19 / 146 | 23 / 88 | 42 / 234 | 42 / 234 |
| **`core_roots_all_configs` (default, stored kind)** | **22 / 150** | **26 / 97** | **48 / 247** | 48 / 247 |
| `any_reading` | 26 / 155 | 30 / 108 | 56 / 263 | 56 / 263 |
The 6 groups (13 copies) that became residual against 0.7.0 are residual in a loss-aware reading of another configuration only (readings residual / readings in which the member set is one whole group, other configurations): TRIM_S01 N12.g6ad485ef 11 / 93 (1 copy), TRIM_S07 N12.g14ed75b3 2 / 11 (2), TRIM_S14 N12.gd4fc2063 7 / 8 (1), CTL_S01 N12.g0930b8cd 12 / 226 (2), CTL_S02 N12.g558b50c6 5 / 9 (1), CTL_S03 N12.g728689ef 3 / 7 (6).
The 8 groups (16 copies) residual only under a sensitivity root keep kind hog / singleton and the flag `residual_under_sensitivity_roots` (TRIM 4, CTL 4).
Against the 0.7.0 smoke folder: `state` and `group` equal for 536 of 536 leaf copies (membership does not depend on the scope); kind changed for 13 copies (hog -> residual 10, singleton -> residual 3). Per-copy states now: assigned_root_stable_group 134 (TRIM) + 125 (CTL), in_residual_group 150 + 97, unresolved_after_analysis 7 + 23; not_in_tree 486 + 1,491 and analysis_not_completed 84 + 114 unchanged. Rows of residual groups carrying a stability word in any of the 7 tables: 0.
Note on the deeper level: the other configurations exist at the primary level only (stability is computed there), so at N0 the default and `core_roots` give the same kind (N0 residual groups: TRIM 3, CTL 7, as in 0.7.0).

## 4. The three groups of decision 39's interim list
| Group | Copies | Kind under the new default | Why |
|---|---|---|---|
| TRIM_S03 N12.gd71902b4 | Gar:LOC128527803; Mac:LOC128527803 | hog (`group_stability` stable), flag `residual_under_sensitivity_roots` | residual in 0 of 17 loss-aware readings of the tree as delivered and in 0 of 34 readings of the other configurations; residual in 1 of the 43 readings of the full root set (a min_dup / midpoint root inside the tree) |
| TRIM_S53 N12.gb56613fc | Gar:LOC128508219 | singleton (stable), same flag | 0 of 5 loss-aware readings, 0 of 10 other-configuration readings; 1 of 17 full-root-set readings |
| TRIM_S53 N12.g37fcd921 | Gar:LOC128508776 | singleton (stable), same flag | 0 of 5, 0 of 10; 1 of 17 |
So no other configuration supports them, and by decision H1 they LEAVE the interim residual list: the only reading that calls them residual is one root of the sensitivity set, which is the false-alarm mechanism measured on the planted cells (B4-7; verifier E18, E22). They stay findable: flag `residual_under_sensitivity_roots` in `group_flags`, and kind residual in the table rows of scope `any_reading`. The interim list was made by a recount under the full root set {definition}.

## 5. SCHEMA FOR READERS: what is new since 0.7.0 (L22, L35, L18, L28, L14)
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

## 6. Patches in L14 and L28 (no analysis logic changed)
| File | Patch | Check (run on a copy in `D:\_tmp_hog_L08fix_2026-12-01\l14_patch_test\`; the L14 RESULTS folder was not written) |
|---|---|---|
| `L14 code\l14_27_residual_check.py` | new optional 2nd argument = B4 run folder or label. For a gfcgraph >= 0.7.0 run: residual groups read from `B4_group_provenance` / `B4_trees`, written to `B4_STORED_residual_groups_<label>.tsv` / `B4_STORED_residual_copies_<label>.tsv`, exit. Otherwise the earlier code runs unchanged after a printed WARNING (recount with the full root set does not describe a 0.7.x run). The CHECK files of 30 Nov are never overwritten by the stored mode. | stored mode on the smoke folder: N12 TRIM 99 groups / 22 residual (150 copies), CTL 90 / 26 (97) = the stored tables |
| `L14 code\l14_24_hog_summary.py` | reads `B4_run_info` of the folders it is given; stops with `REFUSED` when version / root set / scope differ (a run before 0.7.0 counts as "before 0.7.0"), `--force` compares anyway and writes the mix into the summary; new summary keys `copies_assigned_not_residual`, `groups_assigned_not_residual`, `copies_assigned_residual`, `groups_assigned_residual`, `groups_one_Gar_one_Mac_not_residual` + note; earlier keys kept (they include the residual groups). | smoke folder + `L14_CHECK_T2_2026-12-01`: REFUSED with both keys printed; smoke folder alone: TRIM 77 groups / 134 copies not residual, 22 / 150 residual; CTL 64 / 125 and 26 / 97 |
| `L28 code\l28_lib.py` | `b4_run_version(b4_dir)`, `stored_group_kinds(b4_dir, fam)` ({copy: kind} from `B4_copies`; None + WARNING for a run before 0.7.0), `Context.b4_version`, `Context.group_kind`; `root_specs` returns the same list and prints one NOTE that it is the sensitivity set of a 0.7.x run. | new folder: version 0.7.1, kinds read (TRIM residual 150, hog 103, singleton 31); `L14_CHECK_T1_17taxa_2026-12-01`: warning, None |
Left as it is (not among the files the brief allows): `L28 code\l28_b4_residual_check.py` and `l28_b4_planted.py` still recount with `b4.DEFAULT_ROOTS` (their purpose was the defect report of 30 Nov); L22 `fc10\data.py` fallback list `B4_CHECK_residual_copies_2026-11-30.tsv` is still the list of the old recount: with a 0.7.1 run L22 should read `group_kind` (its coding worker).

## 7. Tests and planted cells under the new default
Whole L08 suite (`python -B -W error -m unittest discover -s tests`; 261 before this round, 5 new):
```
...... (266 tests, every one '.')
----------------------------------------------------------------------
Ran 266 tests in 167.949s

OK
```
`python -B gfc_graph.py`: `SELF-TEST PASSED`.
**The 11 planted cells, 200 replicates** (`python -B validation\b4_planted_cells.py`; table `RESULTS\planted_cells_B4_2026-12-01\B4_planted_cells_reps200_core_roots_all_configs_2026-12-01.tsv`; called / tested, each POS- cell alone):
| Cell | right called / tested | residual | unresolved by root | wrong-and-stable | Under 0.7.0 (base receipt) |
|---|---|---|---|---|---|
| POS- B4-1 | 186 / 200 = 0.93 | 0 | 14 | 0 | same |
| POS- B4-2 | 200 / 200 | 0 | 0 | 0 | same |
| POS- B4-3 | 200 / 200 | 0 | 0 | 0 | same |
| POS- B4-4 | 200 / 200 | 0 | 0 | 0 | same |
| POS- B4-5 | 200 / 200 | 0 | 0 | 0 | same |
| POS- B4-6 | 193 / 200 = 0.965 | 0 | 7 | 0 | same |
| POS- B4-7 | 191 / 200 = 0.955 | 0 | 9 | 0 | same |
| POS- B4-8 | 200 / 200 | 0 | 0 | 0 | same |
| POS- B4-9 | 0 / 200 | 200 / 200 (never stable) | 0 | 0 | same |
| POS- B4-10 | 184 / 200 = 0.92 | 0 | 16 | 0 | same |
| known limitation LIMIT-1 | 0 / 200 | 0 | 0 | 200 / 200 (one unflagged group; section 9) | same |
Wrong-and-stable 0 of 200 in every POS- cell; right >= 0.80 wherever it was; 0 differences from the L28 table (full-root-set rows and loss-aware rows without the kind). The values equal those of 0.7.0 because these trees are run without another configuration, so the two scopes read the same readings there; the extra cells below add other configurations. 862.6 s.
**The verifier's 22 extra cells** (`VERIFY_L08_B4_fix_2026-12-01\p5_extra_planted_cells.py`, imported read-only by `D:\_tmp_hog_L08fix_2026-12-01\run_extra_cells.py`; 20 replicates, seed 20261201; they add the 13-taxon panel and a UFBoot-only topology as other configurations; tables in `RESULTS\planted_cells_B4_2026-12-01\verifier_extra_cells_fixround\`). Its column "core" is the kind as stored, i.e. now the new default:
| Cells | Result under the stored kind (new default), 20 replicates each |
|---|---|
| E04, E05, E06, E07, E12, E13, E15, E17, E20 (answer expected right) | right 20 / 20 |
| E08, E09, E14, E18 | right 19 / 20, 1 unresolved by root |
| E22 (noise, no outgroup) | right 17 / 20, 3 unresolved by root |
| E01, E02, E03, E10, E11, E16, E21 (planted node under the support rule) | residual 20 / 20, never stable |
| E19 (no Mac side) | N12 not assessable 20 / 20, every copy `unresolved_after_analysis` |
| all 22 cells, 440 trees | **wrong-and-stable 0**; residual rows carrying a stability word 0; the verdict under "core roots + other configurations" recomputed by the probe from the flags equals the stored kind in every cell (22 of 22) |
| the two cells where `any_reading` differs | E18 right 19 -> 10 (9 residual), E22 right 17 -> 10 (7 residual): the false residual calls of the sensitivity roots, as the verifier found |
Wrong-and-stable is 0 under each of the three scopes. 274 s. (The verifier ran 40-60 replicates x 3 seeds; this is one seed x 20, a re-check of the new default, not a replacement of its run.)

## 8. Commands of the run of record (gfcgraph 0.7.1; next worker)
```
cd F:\data\_WL_GFC_SD_closure_2026-11-29\L08_copy_catalogue_hog_graph\code
python -B validation\b4_rebuilt_trees.py --trees-dir D:\_WL_tree_rebuild_TRIM_CTL_2026-11-29\b4_trees        --label L14_RECORD_T1_17taxa_gfc071_2026-12-02 --model-reports-dir D:\_WL_tree_rebuild_TRIM_CTL_2026-11-29\galaxy_runs
python -B validation\b4_rebuilt_trees.py --trees-dir D:\_WL_tree_rebuild_TRIM_CTL_2026-11-29\b4_trees_T2     --label L14_RECORD_T2_gfc071_2026-12-02        --model-reports-dir D:\_WL_tree_rebuild_TRIM_CTL_2026-11-29\galaxy_runs
python -B validation\b4_rebuilt_trees.py --trees-dir D:\_WL_tree_rebuild_TRIM_CTL_2026-11-29\b4_trees_13taxa --label L14_RECORD_13taxa_gfc071_2026-12-02    --model-reports-dir D:\_WL_tree_rebuild_TRIM_CTL_2026-11-29\galaxy_runs
python -B -c "import gfcgraph as G, os; R=r'..\RESULTS\rebuilt_trees_TRIM_CTL_2026-11-29'; print(G.assert_run_compatible(os.path.join(R,'L14_RECORD_T1_17taxa_gfc071_2026-12-02'), same_as=[os.path.join(R,'L14_RECORD_T2_gfc071_2026-12-02'), os.path.join(R,'L14_RECORD_13taxa_gfc071_2026-12-02')]))"
```
One process at a time (the machine is short of memory); T1 took 10-16 min here, T2 and 13 taxa are smaller. The labels are examples: the date is the day of the run; any label works that does not start with `TEST_`, `B4fix_`, `L14_diag_` (the figure lane takes the newest other folder as its run). All three with the same code: the last line checks it.
Before it, if the coordinator wants disk and run to agree (F8): `python -B validation\b2_family_repertoire.py` (about 10 min) then `python -B validation\b5_og_network_subsets.py` (11-16 min per family); the tree inputs must keep their md5 (receipt F-C03, addendum 7: they do), else the tree lane is told.
After it: `python L14 code\l14_24_hog_summary.py <T1 label> <T2 label> <13taxa label>`; `python L14 code\l14_27_residual_check.py D:\_WL_tree_rebuild_TRIM_CTL_2026-11-29\b4_trees <T1 label>` (stored mode); L18, L28, L22 as in the handoff.

## 9. Where a provisional result could be read as supported (additions to section 10 of the base receipt)
- **1 Gar + 1 Mac group (N1, LIMIT-1).** A group of one Gar and one Mac copy, kind hog, `assigned_root_stable_group`, even `stable`, is one group in the gene tree, not proof of one ancestral gene: after reciprocal loss of two older paralogues the gene tree is a speciation pattern, and the method returns that one group in 200 of 200 planted replicates (and 20 of 20 at three other seeds, verifier P8). On the test trees 63 stored groups have this shape (TRIM 34, CTL 29). Any sentence "one ancestral gene" / "1:1 orthologues" for such a group needs the caveat; the note is printed with the count by the command and written in run info, `B4_copies` and the `l14_24` summary.
- A group of kind hog / singleton with the flag `residual_under_sensitivity_roots` (8 groups / 16 copies on the test trees, the three interim-list groups among them) is written stable: it is residual under one root of the full set.
- `core_roots_all_configs` depends on which other configurations were run for a subset (13-taxon panel only when a projected species is present; consensus topology only when a `.contree` is delivered; repertoire configuration only when it leaves 4 leaves): a subset with fewer configurations has had fewer chances to be called residual.
- Kinds at N0 use the tree as delivered only (no other configuration exists at that level).
- The smoke folder and every number here are test-tree numbers on an unfrozen catalogue.

## 10. Open
1. F8: rerun of b2 / b5 before the record (coordinator's go; rewrites the tree-input tables).
2. A recovery-route column (F9) needs a route table (W38 route letters -> method); not in any file L08 reads.
3. `L28 l28_b4_residual_check.py`, `l28_b4_planted.py` and the L22 fallback list still describe the full root set (section 6).
4. `settings.r3_root_rule` text (author's rule of 29 Nov) not edited; the stored scheme follows decisions 33 / 39 / H1 (PROPOSAL, reversible: `b4.CORE_ROOTS`, `b4.RESIDUAL_SCOPE`).
5. 13 Gar / Mac tree inputs that are not catalogue copies (base receipt, section 7 point 7): unchanged.
6. Order of the final runs {execution version}: section 11.

## 11. Order of the runs
1. Code of the fix round written; related tests passed.
2. One chain, one process at a time: smoke run (first version of the folder) -> 200-replicate planted cells -> the verifier's extra cells -> whole suite -> self-test.
3. While the planted run was going, the six scope columns and `groups_one_gar_one_mac_not_residual` of `B4_root_set_sensitivity` were moved to the END of the row in `gfcgraph\b4.py` (they had been inserted between 0.7.0 columns: caught by the column-order check against the 0.7.0 folder). No value changed. The planted run used the code before that move (it does not write that table); the extra cells, the whole suite (the tail of section 7) and the self-test ran after it.
4. The smoke run was then repeated into the same TEST folder with the final code (the numbers of section 3 were read again from it: equal), and the 3-tree sample folder `TEST_SMOKE_L08fixround_sample_2026-12-01` likewise. No code edit after that.
Logs: `D:\_tmp_hog_L08fix_2026-12-01\fr_smoke.log`, `fr_smoke2.log`, `fr_planted200.log`, `fr_extra.log`, `fr_suite.log`, `fr_selftest.log`; number script `fr_numbers.py`.
