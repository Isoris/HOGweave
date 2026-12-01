# Receipt F-C10, round of 1 Dec 2026: glyph vocabulary, manuscript mode, Fig. 3C drafts (lane L22 of WL12)

State: **IMPLEMENTED_TESTED** (fixtures) and rendered on a CHECK run of the group assignment. Every page is a DRAFT: the run of record
does not exist, the catalogue is not frozen. No manuscript file, placed figure or file of another lane was changed.

## 1. Code (fc10 0.2.0; `code\`)
| Task | Where | What |
|---|---|---|
| C1 residual mark | `fc10\render.py::pill(residual=True)`, `fc10\ms.py::draw_glyphs`, status `assigned_residual` in `config.STATUS` | white label box with a thick outline in the group colour and a dark label; key entry "outlined: residual group, may contain more than one ancestral gene"; the audit fails when a copy of a residual group is drawn as a plain group |
| C2 labels | `config.label_prefix`, `run_is_refused_as_record`; CLI `--of-record` | C until a run is declared of record, then H at the Gar-Mac ancestor only; `--of-record` refused for check / test / earlier-code folders; label source and run label in the footer of every page |
| C3 states and reasons | `config.SCHEMA`, `REASON_CODES`, `STATE_CLASS`, `UNRESOLVED_CODES`; `data.load_assignments`, `annotate`, `_reasons_and_routes` | two-letter code beside the "not in a tree" triangle from column `reason_code`; "unresolved after analysis" (open circle + code of the recorded state) and "analysis not yet completed" (dashed circle) are two marks; a state outside the vocabulary gets its own mark and is counted |
| C4 discovery route | `config.DISCOVERY_CODES`; `ms.draw_track` | capital letters at unannotated candidates, on the side of the track away from the glyphs; read from `discovery_source`, never changes a state |
| C5 same scale | `ms.render_pair` (always on in manuscript mode), `ms.scale_bar` | both tracks at one bp per mm, shorter track centred; scale bar; audit row `identical_physical_scale_bp_per_mm` |
| C6 two modes | manuscript = `fc10\ms.py`; diagnostic = `fc10\render.py` (kept, with C1-C3 added) | manuscript: supported anchors purple, every other gene pale grey, no orange (a neighbour is highlighted only if the neighbour table carries `rearrangement_evidence` = True: no lane writes that column yet), 7 pt labels, taller boxes, magnified inset of the densest stretch (rule in `ms.choose_inset`, PROPOSAL, display only), compact key |
| C7 orthogroup track | `ms.draw_track` (strip), `ms.og_colours` | strip beside each track from catalogue column `orthogroup`, own colours, never the group colours |
| C8 size table | `fc10\extra.py::size_table` | `<page>_SIZES_per_copy.tsv`: genomic span, CDS length (longest transcript), protein length, Pfam accessions, with the cause where a value is missing; no interpretation |
| C9 receipts | this file; `RECEIPT_L22_provenance_table_2026-12-01.md` | |
| also | `extra.assembly_gaps` (runs of N from the FASTA index), `extra.orientation_runs`, `ms.render_fragments`, `ms.crosswalk`, `fc10_fig3c.py` | |

All upstream column names and vocabularies are in ONE block: `fc10\config.py`, `SCHEMA` (aligned with L08 `RECEIPT_L08_B4_residual_rootset_2026-12-01.md`, section 2:
`group_kind` hog / singleton / residual, `assignment_state`, `assignment_cause`, `reason_code` (long names -> two-letter codes), `discovery_source`, table `B4_copy_states_<FAM>.tsv`).
Checked on the L08 sample folder `TEST_SMOKE_L08fix_sample_2026-12-01` (TRIM): all six columns found, 861 copy-state rows read, 5 copies residual, reason codes np / fr / ss / ng / la / lo / ex;
the only fallbacks left there come from the older per-subset test folders.

## 2. Tests (synthetic fixtures; NOT validation on real data)
`python -B -W ignore -m unittest discover -s tests -v` -> `RESULTS\TEST_OUTPUT_fixture_tests_2026-12-01.txt`:
```
Ran 41 tests in 188.402s
OK
```
(23 before; 18 new in `tests\test_round_1201.py`: C1 column / list / not recorded; C2; C3 column, fallback, two states, unknown state; C4; manuscript page audit;
inset; fallbacks named; NEG- residual drawn plain fails; NEG- copy missing fails; diagnostic mode; fragments; L08 receipt vocabulary + copy-states table; size table; CDS from GFF; gaps; runs.)
One test of 30 Nov changed: the byte-identity test of the provenance change drops the columns added today before comparing.
Not done: the independent verifier round (rule "after coding: Opus verifier tries to defeat it") was not run: request to the coordinator.

## 3. Renders (check run `L14_CHECK_T1_17taxa_2026-12-01`; 1200 dpi PNG + PDF with text as text; 183 mm wide; smallest font 6.5 pt, labels 7 pt)
Folder `D:\_WL_GFC_SD_closure_2026-11-29_data\L22_FC10_2026-12-01\`; index `RESULTS\INDEX_renders_all_2026-12-01.tsv`. All audits: 0 FAIL, 0 WARN in manuscript mode.
| Page | File stem | Height mm | Gene slot mm (Gar / Mac) | Copies drawn | Glyphs by state |
|---|---|---|---|---|---|
| R1 small TRIM pair, manuscript mode | `R1_small_TRIM_LG20_LG11\R1_small_TRIM_AFTER_manuscript_mode_2026-12-01` | 138.5 | 3.05 / 2.92 | 10 / 8 = catalogue interval | group 5, residual group 5, single copy 1, not in a tree 4, analysis not completed 3 |
| R1 diagnostic mode (254 mm page) | `..._AFTER_diagnostic_mode_2026-12-01` | 194.4 | n/a | 10 / 8 | same; 1 WARN (smallest text 6.5 pt at design scale = the codes) |
| R1 before / after PDF | `R1_small_TRIM_BEFORE_AFTER_2pages_2026-12-01.pdf` | | | | page 1 = picture the author commented on; page 2 manuscript mode; page 3 diagnostic mode |
| R2 layout (a) full width | `R2_fig3C_TRIM16_LG02_LG08\Fig3C_DRAFT_layout_a_full_width_2026-12-01` | 187.4 | 2.24 / 1.74 (median copy box 0.44 / 0.40) | 109 glyphs: 57 / 51 catalogue copies + 1 named copy outside the catalogue; named 45 / 41 | group 6, residual group 46, single copy 7, not in a tree 49, not a catalogue copy 1 |
| R2 layout (b), 0 genes between | `..._layout_b_fragments_0_genes_between_2026-12-01` | 171.7 | 8.17 / 3.94 | 70; named 36 / 20; not drawn 12 / 27 | residual 35, group 3, single 4, not in a tree 27 |
| R2 layout (b), 1 gene between | `..._fragments_1_genes_between_2026-12-01` | 205.1 | 6.93 / 3.99 | 88; named 39 / 31; not drawn 8 / 13 | residual 41, group 5, single 4, not in a tree 37 |
| R2 layout (b), 2 genes between | `..._fragments_2_genes_between_2026-12-01` | 187.3 | 5.87 / 4.48 | 97; named 39 / 38; not drawn 8 / 4 | residual 44, group 5, single 5, not in a tree 42 |
Checked by the audit on the Fig. 3C pages: named copies 45 / 41 = record table of the locus; frameshift flags 38 of 45 / 40 of 41; orientation runs 10 / 2 = record table;
no run of N in either interval (no assembly gap to draw); both tracks 10,894.5 bp per mm in layout (a); fragments at 2.1-3.1 kb per mm.
Pages opened and looked at by me: R1 manuscript (final 1200 dpi), R1 diagnostic (300-dpi pass), layout (a) (300-dpi pass, before two key fixes), layout (b) 1 gene (300-dpi pass) and 2 genes (final).
Layout (a) and (b) 0 / 1 final files rest on the audit for the last fixes (key wrapping, coordinate labels).

## 4. Fallbacks used (the check run was written before the L08 schema; named in every audit, row `fallbacks_used_because_columns_absent`)
- `assignment_state`: column absent -> state read from column `state` of `B4_copies`.
- `group_kind`: column absent -> residual groups from `L14 RESULTS\B4_CHECK_residual_copies_2026-11-30.tsv` (the tree lane's list for the check runs; 155 TRIM rows).
- `reason_code`: column absent -> code from the text of catalogue column `reasons` (prefix table in the config block; a text with no match is drawn `ot`).
- `discovery_source`: column absent -> tokens of catalogue column `sources_of_copy`.
Never from the look of a sequence.

## 5. Differences with their cause
- 57 / 51 catalogue copies in the drawn interval against 45 / 41 in the text {definition}: the text counts genes named under the TRIM-16 family label; the catalogue adds 13 / 10 copies (8 pseudogene records, 7 unannotated candidates, 4 de novo models, 4 annotated under another label). Drawn as separate box classes; the title and the legend count 45 / 41.
- One named C. gariepinus copy (LOC128541170) has no supported or candidate catalogue row in the interval {definition}{data version}: drawn with a square mark; its row and the catalogue state are in the source table.
- Labels: the manuscript pages number the groups along the page (C1 ...); the 30 Nov picture used the lookup numbers of the test runs (H2, H3, H4) {execution version}{definition}; crosswalk file beside each page.
- Diagnostic page of 30 Nov vs today: groups now come from the 17-taxon check run, not from the per-subset test runs {execution version}.

## 6. What the drafts show (observation on a check run; no claim)
In the TRIM-16 locus 46 of the 52 grouped copies sit in ONE residual group (C1; 27 Gar, 19 Mac); 3 other groups hold 6 copies; 49 of 109 copies are not in a tree (recorded reasons np, fr, nd, lo).
The facet therefore shows physical organization, orientation runs and recovery state much more than group structure, until the run of record resolves the residual group.

## 7. Known blemishes of the drafts
Window-end coordinates are crossed by link lines in the pair layout; some triangle codes touch a neighbouring stem in crowded rows; layout (a) needs 4 rows of glyphs with leaders on the Gar track;
the key takes 11-13 lines (about 45 mm); gene names of neighbours are not drawn in manuscript mode (decision 23 allows it; the diagnostic page has them).
Reader words of two discovery letters (A "missed-copy alignment route", K "family candidate list") are my wording of the catalogue tokens `wl06_h1` and `candidate` {definition}: to be confirmed.

## 8. Open choices for the author
1. AD247: layout (a) one axis, both haplotypes with links and two insets (boxes 0.4 mm, 4 glyph rows), or layout (b) fragments as rows (boxes 1.2-1.7 mm, no links, 12-39 copies of the locus not drawn)?
2. AD042 (only for b): 0, 1 or 2 genes between copies: 8 / 9 / 7 intervals drawn; copies outside every fragment 39 / 21 / 12.
3. Should the 13 / 10 catalogue copies outside the 45 / 41 be drawn in the main facet (as now) or only in the supplement?
4. Local labels (C1 ... numbered along the page) or the stable lookup numbers of the gallery?
5. Reason codes: two letters with the words in the key (as drawn), or fewer classes?
6. Keep the orthogroup strip and the discovery letters in the main facet, or move them to the diagnostic version (shorter key)?
7. Neighbour gene names in the manuscript version: none now; add the nearest anchors?

## 9. Requests to the coordinator
Run the one command of `RESUME_STATE.md` when the run of record exists; send an Opus verifier against `ms.py` / `data.py`; confirm the reader words of the two discovery tokens with the L08 owner;
legend rows `RESULTS\LEGEND_ROWS_fig3C_L22_2026-12-01.tsv` go to the doc owner only after AD247.

agent: FABLE_FC10
lane: WL12 L22
order: F-C10 (round 2026-12-01)
status: IMPLEMENTED_TESTED
blocker: assignment run of record; author decisions AD247 and AD042
code_ref: F:\data\_WL_GFC_SD_closure_2026-11-29\L22_FC10_microsynteny_hog_glyphs\code
test_ref: F:\data\_WL_GFC_SD_closure_2026-11-29\L22_FC10_microsynteny_hog_glyphs\code\tests\test_round_1201.py
result_ref: D:\_WL_GFC_SD_closure_2026-11-29_data\L22_FC10_2026-12-01
evidence_kind: fixture tests + drafts on a check run (not of record)
