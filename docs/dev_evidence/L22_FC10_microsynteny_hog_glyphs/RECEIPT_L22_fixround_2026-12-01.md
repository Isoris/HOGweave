# Receipt F-C10, the ONE fix round of 1 Dec 2026: verifier findings V01-V15 and author decisions D1-D4 (lane L22 of WL12)

Code fc10 0.3.0. Every page is still a DRAFT (groups from the check run `L14_CHECK_T1_17taxa_2026-12-01`; no run of record exists). No manuscript file, placed
figure or file of another lane was changed. First drafts kept; new renders in `D:\_WL_GFC_SD_closure_2026-11-29_data\L22_FC10_2026-12-01\round2\`.
Finding numbers are the verifier's (`VERIFY_L22_2026-12-01\VERIFY_REPORT_L22_2026-12-01.md`); where the coordinator's message numbered differently, both are given.

## 1. Author decisions
| Decision | State | Where |
|---|---|---|
| D1 main facet = layout (a), full page width | done | `fc10_fig3c.py fig3c` draws layout (a) only; layout (b) code kept (`--fragments 0,1,2`), not rendered |
| D2 strips / letters / codes only in the diagnostic version | done | `ms.render_pair(detail="main" | "diagnostic")`; test `test_D2_D3_D4_main_version` |
| D3 further catalogue records to the supplement only | done | main: the 45 / 41 copies of the text; key line states the rule; audit row `not_drawn_or_dropped` lists the 23 records left out (13 Gar, 10 Mac) |
| D4 anchor names | done | gene symbols written on the supported one-to-one links (7 on Fig. 3C: cfap206, il20ra, med23, epb41l2, tmem200a, l3mbtl3, itsn2a; 9 on the small pair); audit row `anchor_names_written`; names collide with nothing (audit) |
| LOC128541170 (Gar; one of the 45, no catalogue row under its id) | done | drawn with its own keyed square mark; cause in audit row `named_copies_without_a_catalogue_row` {definition}; the catalogue record overlapping it is a second record and is not drawn in the main facet |

## 2. Verifier findings
| Finding | State | What was done; test |
|---|---|---|
| V01 `--of-record` by name only | fixed | `data.check_run_of_record`: folder must exist under the assignment root with that exact name, gfcgraph >= 0.7.0 in `B4_run_info`, columns `group_kind` + `assignment_state`, `B4_copy_states`; check / test / earlier-code names refused in any letter case, names with spaces refused; a run of record is never completed from test folders; a named run that gives no row stops the command; audit rows `run_of_record_without_fallback` (FAIL on any fallback or "not recorded" residual kind) and `stamp_present_unless_of_record`; the renderers add a default stamp. Tests `test_V01_*`. Probes on real data: `DOES_NOT_EXIST` refused; `TEST_SMOKE_L08fix_2026-12-01 --of-record` refused (output in section 4) |
| V02 one-copy residual group | fixed | residual kind read before the member count; `singleton` taken from `group_kind` when the column exists; `test_V02_*` |
| V03 residual kind per group | fixed as an audit stop | audit row `one_residual_kind_per_group` FAILS (no page) when the rows of one group disagree; nothing is harmonised silently; `test_V03_*` |
| V04 `leaf_excluded_from_assignment` | fixed | own state "excluded from the assignment" with its recorded reason code; "masked interval" only for `excluded_assembly_interval`; `test_V04_*` |
| V05 reason fallback split | fixed | split on ';' outside parentheses only; prefixes for "copy in an excluded assembly interval" (ex) and "low-complexity" (lc); `test_V05_*`. The spurious "ot" is gone from the pages |
| V06 reasons from the current per-copy record | fixed | `B4_copy_states` of the run when present; else of the folder given with `--copy-states-from` (used for the check-run drafts: `TEST_SMOKE_L08fix_2026-12-01`); else the 29-Nov catalogue text; the source is printed in the footer of every page; `test_V06_*`. Effect on the check-run pages: reason codes now np / fr / ss / ng (was np / fr / fr+nd / lo+ot+nd); 2 Fig. 3C copies and 3 small-pair copies are "analysis not yet completed" |
| V07 second records | fixed | `ms.mark_nested`: a record overlapping another drawn copy on the same strand over >= half of the shorter one is a second record (kept copy: named in the text, else annotated, else longer); not counted, not drawn in the main version, own mark in the diagnostic version, listed in audit row `nested_records`. Fig. 3C: 4 (1 Gar, 3 Mac); small pair: 3 (title now "8 and 7 copies", was 10 and 8). Two pairs of NAMED copies that overlap 96 % are left as two copies (both are in the 45 / 41 of the text): open point 3. `test_V07_*` |
| V08 widened boxes | fixed | key line "box width = gene length, but boxes narrower than 0.4 mm are drawn 0.4 mm wide (n of N copy boxes)"; audit row `boxes_widened_to_the_drawing_minimum`; legend sentence changed; `test_V08_*` |
| V09 audit blind to code texts | fixed | code and name texts are in the overlap checks; text-text and glyph-text collisions now FAIL; codes and names sit on a white ground so no stem or link runs through the letters; window ends moved out of the link zone into one line under the panel; `test_V09_*` (planted collision stops the export). NOT fixed: a mark can still sit on the stem of a neighbouring copy in crowded stretches (the stem passes behind the mark) |
| V10 two subset trees disagree | fixed | code `st`; `test_V10_*` |
| V11 layout (b) notes | partly | title of the fragments pages now says "rows in assembly orientation"; no key entry for records without a strand (none occurs in the two loci); layout (b) is dropped from the main facet |
| V12 colours (coordinator's "V11") | fixed | no purple and no teal / blue-green among the group colours; residual outline no longer beside the family teal; `test_V12_*` |
| V13 legend rows (coordinator's "V12") | fixed | `RESULTS\LEGEND_ROWS_fig3C_L22_fixround_2026-12-01.tsv`: layout (a) only, against the newest documents by time (`Manuscript_draft_v223_01_DEC_2026_MAIN.docx`, `Manuscript_v163zr_SHORT_SatDNA_01_DEC_2026.docx`), old strings found exactly once; square mark, box-width rule, records not drawn, the 500-kb rule named, window 40 kb beyond the cluster |
| V14 small items (coordinator's "V13 / V14") | fixed / partly | PDF renamed `..._BEFORE_AFTER_3pages_...`; both versions of a locus now come from one renderer (`ms.py`), so "analysis not completed" has one glyph and both have one scale; the 48-page gallery renderer (`render.py`) got the note "each track has its own scale" but keeps its dotted-centre glyph (not redrawn in this round) |
| V15 | no change | fails loud already |

## 3. Tests (synthetic fixtures; NOT validation on real data)
`python -B -W ignore -m unittest discover -s tests -v` -> `RESULTS\TEST_OUTPUT_fixture_tests_fixround_2026-12-01.txt`: 54 tests (41 before + 13 in `tests\test_fixround_1201.py`); tail in the final message of the round and at the end of that file.
Changed expectations of earlier tests: `test_round_1201` draws the diagnostic version where it checks strips and codes; the of-record label test uses a fixture with the schema columns.

## 4. Renders (1200 dpi PNG + PDF with text as text; 183 mm; smallest font 6.5 pt; all audits 0 FAIL, 0 WARN, exported in strict mode)
| # | Page | File (under `...\L22_FC10_2026-12-01\round2\`) |
|---|---|---|
| 1 | Fig. 3C main facet, layout (a), D1-D4 | `R2_fig3C_TRIM16_LG02_LG08\Fig3C_DRAFT_main_facet_full_width_2026-12-01.png / .pdf` |
| 2 | Fig. 3C diagnostic (supplementary) version | `R2_fig3C_TRIM16_LG02_LG08\Fig3C_DRAFT_diagnostic_version_all_records_2026-12-01.png / .pdf` |
| 3 | small TRIM pair, both versions | `R1_small_TRIM_LG20_LG11\R1_small_TRIM_manuscript_version_2026-12-01`, `..._diagnostic_version_2026-12-01`, `R1_small_TRIM_BEFORE_AFTER_3pages_2026-12-01.pdf` |
| 4 | Fig. 3C main facet on the L08 0.7.0 test folder (stamped TEST) | `smoke_schema_test\R2_fig3C_TRIM16_LG02_LG08\Fig3C_DRAFT_main_facet_full_width_2026-12-01.png / .pdf` |
Indexes: `RESULTS\INDEX_renders_round2_all_2026-12-01.tsv`, `RESULTS\INDEX_renders_round2_smoke_schema_test_fig3c_2026-12-01.tsv`. Beside each page: `_AUDIT.tsv`, `_SIZES_per_copy.tsv`, `_LABEL_CROSSWALK.tsv`.

Main facet (page 1), from its audit: copies drawn 45 / 41 = the copies of the text (86 glyphs); catalogue check 57 / 51 = drawn + left out; left out 23 (13 / 10), of them 4 second records;
glyphs: residual group 46, group 6, single copy 7, not in a tree 24, analysis not yet completed 2, no catalogue row 1; boxes widened 48 of 112 (insets counted); anchors named 7;
gene slot 2.69 / 2.04 mm; height 183.3 mm; insets Gar 4.198-4.344 Mb x 8.0, Mac 40.877-41.169 Mb x 4.0; links not drawn: 3 unsupported one-to-one, 48 ambiguous, 2 to records not drawn.

Real-schema test (page 4): the patched schema path ran on real data with `fallbacks_used_because_columns_absent` = none (group kind, states, causes, reasons and discovery sources all from the run's columns and its
`B4_copy_states`). Against the check-run page: the same 86 copies get the same classes (residual group 46, group 6, single copy 7, not in a tree 24, not completed 2, no catalogue row 1) and the same four group labels;
the picture differs only in stamp and footer. The 46 residual copies of the residual-copies list = `group_kind residual` of the new code. `--of-record` on this folder is refused (test-run name).

## 5. The rule behind 45 / 41 (flag for the coordinator)
The 45 / 41 and the drawn interval come from the record-table row "cluster rule: gap 500 kb, >= 3 members, baseline, superseded by spec 13" of `L21 ... TRIM16_locus_architecture_record_2026-11-30.tsv`,
family label "ubiquitin-protein ligase trim16-like" {definition}. The legend row names the 500-kb rule. If the rank-first rule becomes the rule of record (AD042), the locus and its counts must be re-read: constant `RULE_3C` in `fc10_fig3c.py`.

## 6. Open (not patched half-way)
1. Marks on a neighbour's stem in crowded stretches (V09, the part not fixed); inset wedge lines pass behind glyph rows.
2. The gallery renderer `render.py` (48 pages of 30 Nov) still has its own glyph for "analysis not completed" and unequal scales (noted on the page); a gallery rerender through `ms.py` was not part of this round.
3. Two pairs of named copies overlap 96 % on one strand (Gar LOC128506393 / LOC128506368, Mac LOC128515064 / LOC128506771): both stay copies because both are in the 45 / 41; question for the catalogue owner whether each pair is one gene.
4. Reader words of the discovery letters A and K are still my wording of the catalogue tokens {definition}.
5. Supplementary figure number of the diagnostic version: placeholder in the legend row, to be given by the doc owner.
6. Section L of the author input (component composition under the LP01 barcode; a part linking the clusters to the components) is not in this lane's brief and was not started.
7. No second verifier pass was run on this round.

agent: FABLE_FC10
lane: WL12 L22
order: F-C10 (fix round 2026-12-01)
status: IMPLEMENTED_TESTED
blocker: assignment run of record
code_ref: F:\data\_WL_GFC_SD_closure_2026-11-29\L22_FC10_microsynteny_hog_glyphs\code
test_ref: F:\data\_WL_GFC_SD_closure_2026-11-29\L22_FC10_microsynteny_hog_glyphs\code\tests\test_fixround_1201.py
result_ref: D:\_WL_GFC_SD_closure_2026-11-29_data\L22_FC10_2026-12-01\round2
evidence_kind: fixture tests + drafts on a check run + one render on a real 0.7.0-schema test folder (not of record)
