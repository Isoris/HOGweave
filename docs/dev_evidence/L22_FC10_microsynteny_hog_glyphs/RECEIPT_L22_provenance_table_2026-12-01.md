# Receipt: the figure lane reads the group-provenance table (change of 1 Dec 2026; receipt written afterwards)

Written by the worker of the following round (1 Dec, later the same day) from the code and its tests, because the change was
delivered without a receipt. Nothing in this receipt was re-designed; it records what the code does.

## What changed (file `code\fc10\data.py`)
| Function | Change |
|---|---|
| `_provenance(folder, fam, d, run)` (new) | reads `B4_group_provenance_<FAM>.tsv` of a run folder as text; join key (`subset_id`, `level`, `group`): the group of `B4_copies` at its primary level, column `group_<L>` at another level; a provenance row whose key is not in `B4_copies` is counted and named in the run log, never used; duplicate keys: first row kept, counted |
| `load_assignments(p)` | when the table exists: `group_root_node_id` = `gene_tree_node_id`; `node_cut_support` = `SH-aLRT <v> / UFBoot <v> (<meets_high_confidence>)` followed by the stability text that was there before; when the table is absent both fields keep the earlier text; one log line per run folder in `p["run_log"]`, also printed |
| `assignment_runs(p)` | among the folders that are not test folders, the newest one WITH the provenance table is preferred; without any such folder, the newest (as before); a run named with `--assignment-run` is never overridden |

No colour, label or figure element changed with this change: the two fields are columns of the plot table and of the source data.

## Tests (`code\tests\test_provenance.py`, 4 tests; synthetic, NOT validation on real data)
- POS-: fields filled from a planted table (two groups at the primary level, one at N0); stability text kept after the support.
- NEG-: no table -> every table of the data layer identical byte for byte to the code before the change (`tests\ref\data_before_2026-12-01.py`), and the log says ABSENT.
- NEG-: a planted row with an unknown group -> reported in the log, not used.
- Finder: newest run with the table preferred; a named run never overridden.
State on 1 Dec, end of the following round: the 4 tests pass inside the whole suite (tail in `RECEIPT_L22_round_2026-12-01.md`). The byte-identity
test now takes the columns added on 1 Dec (list `data.NEW_COLUMNS`) out before comparing; every earlier column is still compared byte for byte.

## Real data
`L14_CHECK_T1_17taxa_2026-12-01`, TRIM: 100 provenance rows read, 100 joined, 0 not joined (log line of the run of this round).
The per-subset test folders `B4fix_*` have no such table: their copies keep the earlier text, and the log says so.

## Limits
The support printed is that of the branch above the group's node; the node whose call cut the group off differs by root and is in the
provenance table (`cut_above_group_over_roots`), not in the plot table.

agent: FABLE_FC10
lane: WL12 L22
order: F-C10 (provenance table reader)
status: IMPLEMENTED_TESTED
code_ref: F:\data\_WL_GFC_SD_closure_2026-11-29\L22_FC10_microsynteny_hog_glyphs\code\fc10\data.py
test_ref: F:\data\_WL_GFC_SD_closure_2026-11-29\L22_FC10_microsynteny_hog_glyphs\code\tests\test_provenance.py
evidence_kind: fixture tests + one real check run read
