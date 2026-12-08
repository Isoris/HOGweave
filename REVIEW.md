# HOGweave: review of 8 Dec 2026 (lane WL88, branch `review-2026-12-08`)

Reviewer: coding agent of lane WL88. Start state: master 0f28677 (the commit behind the published record 10.5281/zenodo.24755046).
Nothing was pushed, tagged or sent to Zenodo. No tree was built and no WSL step was run; the existing trees and tables were reused.

Maturity labels used below (author rule of 8 Dec): [TESTED], [EXPERIMENTAL], [METHOD NOT YET CORRECT]. The full table is printed by
`python hogweave_cli.py maturity`.

## 0. Follow-up round of 8 Dec 2026 (resolutions of receipt RECEIPT_WL88_WL89_2026-12-08)

This section is newer than sections 1 to 7 and replaces what they say about the root-rule default, the version labels, the candidate ids and the sync tool.

**0.1 Root rule switched (resolution WL88-Q2; author decision ROOTRULE.SWITCH.TIMING) and corrected after the verify (gfcgraph 0.7.7).** The stored scheme of a B4 run is the author's rule: every fewest-duplication root, ties kept (`b4.CORE_ROOTS = b4.AUTHOR_ROOTS`; scheme id token `every_fewest_duplication_root`). Outgroup, loss-aware and midpoint roots are the sensitivity set and decide no stored group. The earlier scheme stays selectable (`--root-rule H19_loss_aware_2026-12-01`; it keeps its outgroup root in the primary set, so it gives the stored tables back).

History of this day: gfcgraph 0.7.6 (first follow-up round) still had the outgroup root in the primary set (token `...+outgroup`). The independent verify (`REPORT_WL88_rootrule_verify_defeat_2026-12-08.md`) reproduced the numbers and the control and named this deviation from the author's rule. 0.7.7 moves the outgroup root to the sensitivity set. The numbers below are those of 0.7.7; the difference to 0.7.6 is given.

Labels: B4 tables made before 8 Dec 2026 (loss-aware scheme) and every matrix, level table, figure and manuscript number built from them [METHOD NOT YET CORRECT]; the 0.7.7 code [TESTED]; the rerun tables of 0.7.7 and of 0.7.6 [EXPERIMENTAL] (the 0.7.7 tables were made after the verify and no verifier has seen them).

Planted cells under the author's rule (seed 20261130, 20 replicates per cell, 11 cells; the same numbers with and without the outgroup root in the primary set):

| cell | planted history | author's rule: right / residual / unresolved / wrong and stable | loss-aware scheme (verifier's probe, same replicates) |
|---|---|---|---|
| B4-1, B4-5, B4-10 | duplication before the Gar-Mac split | right 0.95, 1.0, 0.85 | the same |
| B4-6 | before the split, Mac lost from one paralogue | right 0.70, unresolved 0.30: BELOW the 0.80 threshold | right 0.95 |
| B4-7 | before the split, low support on other branches | right 0.40, residual 0.55, unresolved 0.05 | right 0.95 |
| B4-2, B4-3, B4-4, B4-8 | duplication AFTER the split (lineage-specific) | right 0, unresolved 1.0 | right 1.0 |
| B4-9 | before the split, planted node under the support rule | unresolved 1.0 | returned as residual 1.0 |
| LIMIT-1 | reciprocal loss (known limit of tree methods) | unresolved 1.0, wrong and stable 0 | wrong and stable 1.0 |

Stated plainly: **recovery of planted duplications after the split drops from 100 % (20 of 20) to 0 % (0 of 20), by design of the author's rule.** The tied fewest-duplication roots give several partitions for such copies, so they are reported unresolved by root and are not written as a group. No cell has a wrong group written stable (0 of 220), and the reciprocal-loss cell changes from wrong and stable in 20 of 20 to unresolved in 20 of 20. Cell B4-6 does not reach the 0.80 threshold.

Rerun of TRIM16-like and C-type lectin (Windows, existing T1 17-taxon trees of `D:\_WL_tree_rebuild_TRIM_CTL_2026-11-29\b4_trees`, no tree inference; code of this branch on the lane data through `tools/run_b4_on_lane_data.py`). A = stored scheme (run `L14_RECORD_T1_17taxa_gfc071_2026-12-01`, loss-aware roots + outgroup root); B1 = rerun of 0.7.6 (author's roots + outgroup root in the primary set; folder `AUTHOR_RULE_T1_17taxa_gfc076_2026-12-08`); B2 = rerun of 0.7.7 (author's roots only; folder `AUTHOR_RULE_NO_OUTGROUP_T1_17taxa_gfc077_2026-12-08`), all under `E:\_WL88_HOGweave_rootrule_2026-12-08\B4\`. Counts are counts of the family tables (primary level, Gar-Mac ancestor), not family sizes:

| quantity | TRIM16-like A | B1 | B2 | B2 - A | C-type lectin A | B1 | B2 | B2 - A |
|---|---|---|---|---|---|---|---|---|
| copies in the table | 861 | 861 | 861 | 0 | 1,850 | 1,850 | 1,850 | 0 |
| copies with a group | 284 | 269 | 269 | -15 | 222 | 180 | 184 | -38 |
| copies unresolved by root | 7 | 22 | 22 | +15 | 23 | 65 | 61 | +38 |
| groups (member sets) | 99 | 95 | 95 | -4 | 90 | 79 | 81 | -9 |
| groups of kind hog | 46 | 44 | 44 | -2 | 42 | 38 | 39 | -3 |
| groups of kind singleton | 31 | 28 | 28 | -3 | 22 | 21 | 21 | -1 |
| residual groups | 22 | 23 | 23 | +1 | 26 | 20 | 21 | -5 |
| copies in residual groups | 150 | 145 | 145 | -5 | 97 | 68 | 70 | -27 |
| copies in root-stable groups (not residual) | 134 | 124 | 124 | -10 | 125 | 112 | 114 | -11 |
| groups not residual with Gar and Mac copies | 38 | 37 | 37 | -1 | 36 | 34 | 35 | -1 |
| groups not residual, Gar only / Mac only | 28 / 11 | 26 / 9 | 26 / 9 | -2 / -2 | 22 / 6 | 21 / 4 | 21 / 4 | -1 / -2 |
| groups of one Gar + one Mac copy, not residual | 34 | 34 | 34 | 0 | 29 | 28 | 29 | 0 |
| member sets also in A / with the same kind / not in A | | | 95 / 92 / 0 | | | | 79 / 78 / 2 | |
| copies whose state, member set or kind changed against A | | 20 | 20 | | | 44 | 48 | |

- **What the rule does to the stored groups.** TRIM16-like: it removes 4 groups and relabels 3 kept groups as residual (1 of kind hog, 2 singletons); no new group. C-type lectin: it removes 11 groups, relabels 1 kept group (kind hog) as residual, and gives 2 groups that the stored scheme did not hold (one of kind hog with one Gar and one Mac copy, one residual; 4 copies). Those 4 copies were unresolved in the stored scheme because its primary set held the outgroup root.
- **Effect of the outgroup root (B1 against B2).** TRIM16-like: no copy changes (6 fewer roots run over 15 trees). C-type lectin: 4 copies change, all from unresolved by root to a group (2 to a root-stable group, 2 to a residual group); 8 fewer roots run over 18 trees.
- Copy transitions A -> B2, TRIM16-like: residual group -> unresolved 10; root-stable group -> unresolved 5; root-stable group -> residual group 5. C-type lectin: residual group -> unresolved 31; root-stable group -> unresolved 11; root-stable group -> residual group 2; unresolved -> root-stable group 2; unresolved -> residual group 2.
- Control {execution version}: the loss-aware rule run with the same code gives the stored tables back copy by copy (0 of 861 and 0 of 1,850 copies changed; 0.7.6 control checked by the verifier, 0.7.7 control run in this round: also 0 of 861 and 0 of 1,850). So the differences come from the root rule {definition}, not from the code version.
- Tables: `E:\_WL88_HOGweave_rootrule_2026-12-08\compare\stored_vs_author_no_outgroup\`, `...\author076_vs_author_no_outgroup\`, `...\stored_vs_author\` (0.7.6), `...\stored_vs_control\`: `B4_compare_<FAM>_{counts,transitions,copies_changed,groups}.tsv`.
- Not done, and held on purpose: the downstream tables (hogweave matrices, levels, hogweave_export, figures, manuscript numbers) were NOT rebuilt. `hogweave/universe.py` (0.1.1 and 0.2.2 copies) can now refuse a run folder that is not of the author's scheme and gfcgraph >= 0.7.7 as the run that results are read from (`record_gate(require_author_scheme=True)`, environment switch `HOGWEAVE_REQUIRE_AUTHOR_SCHEME=1`); the switch is off until the rerun is taken over, and `run_hogweave.py` writes `CAUTION_ROOT_SCHEME.txt` into every output folder made from another scheme.

Tests: `tests/test_root_rule_review.py` has 12 tests, all run in the repository (the planted cells read the 17-species collapsed species tree from the tracked folder `fixtures/family_nlr/trees/`, the same file as in the real-data folder; no skip). The planted values are pins of this fixed-seed run, read against the planted truth. With 0.7.7 the B4-related suites were run in the repository copy (test_root_rule_review, test_b4_residual_rootset, test_b4, test_group_provenance, test_families, test_reconcile, test_review_defects): 132 tests, 125 pass, 1 skipped, 6 do not pass for causes outside the change {missing fixture: the real-data folder fixtures/family_ctl; absolute lane paths of sibling lanes}; 5 of the 6 are in the failing list of master. The complete L08 suite (342 tests) was last run on 0.7.6 on a scratch copy: the same 26 failing items as master, none new; it was not repeated on 0.7.7. The suites that pin the outcomes of the earlier scheme (test_b4, test_b4_residual_rootset, test_group_provenance, test_families) select that scheme by name. Gate tests: `lanes/WL65_hogweave_levels_0.2.1/code/tests/test_review_fixes.py` (4 tests); the L35 suite (66 tests) passes with the gate change.

**Candidate ids, one-bp rows (optional point of the verify).** All 11 rows have the row end 1 bp above the id end. One was checked against its anchor record: `Gar:braker3:C_gar_LG20:19918138-19921624:-` is the BRAKER3 gene g18221 (19,918,138-19,921,624 in the GFF); the copy merges it with a candidate record and a wl06_h1 record and its row ends at 19,921,625. So the difference is the anchor record against the merged interval, as for the other rows; which of the two other records ends 1 bp later, and why, was not examined.

**0.2 Version labels (resolution WL88-Q1).** Levels step 0.2.2 (lane copy), object graph `hogweave_graph` 0.2.0, portable layer 0.3.0.dev0, gfcgraph 0.7.7. The published name is unchanged until a release.

**0.3 Candidate ids (resolution WL88-Q6): reissue prepared, stored tables not rewritten.** Cause {definition}, read in `gfcgraph.copies._copy_id`: a candidate copy gets its id from the interval of its anchor evidence record, while the row holds the merged interval of all evidence records of the copy. On the copy table of the stored run: 923 ids that end with a strand, 115 of them differ from their row (the counts of the integration lane), plus 2 ids of pseudogene records without a strand (pattern not covered by that count): 117 ids to reissue (106 with the row interval containing the id interval, 11 with one end 1 bp off; sources wl06_h1 97, braker3 18, lifton_pseudogene 2). `hogweave export reissue-ids` writes the plan and the alias rows; `hogweave export annotate --id-aliases <plan>` writes the new ids with the stored ids as crosswalk aliases. Plan: `D:\_WL_TOOLS_SUITE_2026-12-08\WL88\RESULTS\reissue_candidate_ids_2026-12-08\`.

**0.4 Sync tool.** `tools/sync_from_lanes.py` has rows for WL65, WL65s (run helpers), WL58 and WL68, a `keep_repo` list per lane (files edited or written in this repository are neither overwritten nor removed) and replaces the manifest rows of the lanes named with `--lane`. `SYNC_MANIFEST.tsv` now lists the three new lane folders and the edited L08 files. The multispecies module was resynced from its lane (six files had changed since the first copy); its 38 tests pass.

**0.5 Still open for the author:** Q3 (one model-transcript rule), Q4 (IgH), Q5 (NLR family definition), Q7 (per-segment IgH presence per fish); section 7.

## 1. What was read

| source | what it holds | used for |
|---|---|---|
| `F:\data\HOGweave` (master) | lane packages under `lanes/<lane>/code`: gfcgraph 0.7.5, gfcrank, fc05_controls, gfcarch, fc10, hogweave 0.1.1, hogweave_export 0.1.1, scripts | base of the review |
| `E:\_WL_NLR_HOGweave_EDF_2026-12-07\code_0.2.1` and the WL65 reports on `D:` | hogweave 0.2.1: levels, explicit HOG layer, four kinds of checks, B4 rebuilt with the S02 tree | merged (section 3) |
| `D:\_HOGweave_repertoire_workline_v1.1_2026-12-06_zip` | specification files only (no code): copy - transcript crosswalk, transcript-aware variants, domain strips, biological-annotation module | two items implemented, the rest listed in section 6 |
| `D:\_WL_HOGweave_KWeave_integrated_upgrade_2026-12-06` | `hogweave_graph` (object graph) on the HOGweave side; kweave03 - kweave11 on the KWeave side | `hogweave_graph` merged; the KWeave packages stay with KWeave |
| author rule "unresolved over loss-minimised groups" (3 Dec) and the request `REQUEST_to_HOGweave_root_rule_and_genomic_layers_2026-12-03.md` | root rule; four evidence layers | sections 2 (F3) and 3 |
| `D:\_WL_gene_transcript_architecture_2026-12-07` (WL71, `genearch`) | model-transcript rule | ported (`hogweave_modules/transcripts.py`) |
| MS1 IgH work: review item R15 (`F:\data\thesis_ready\AUDIT_2026-11-17\REVIEW_ITEMS_2026-11-19\R15_IG_TCR_GERMLINE`, tables in `D:\IG_TCR_annotation_2026-11-19\calls`), MS1 r99 text and SI | segment definitions, numbers | IgH module (section 4) |
| `F:\data\WeaveSuite\weavesuite\contract.py`, `docs/SPEC.md`, `docs/CHANGE_REQUESTS_WL86-89.md` (lane WL90) | shared ids, table form, change requests CR-ALL-1..8 and CR-88-1..8 | `hogweave_modules/contract.py`, INTERFACE.md |
| `D:\_WL_multispecies_haplotype_correspondence_2026-12-07\hogweave_multispecies` (WL68) with its merge note | multispecies module | merged (section 3) |

## 2. Findings

Each finding: what was seen, the evidence, what was done on this branch, what stays open.

**F1. The repository is a set of lane snapshots, not one installable tool.** 182 lines in 44 files hold absolute paths (`docs/ABSOLUTE_PATHS.md`); packages import sibling lanes by absolute path; there was no single command and no interface document. Done: a portable layer `hogweave_modules/` (standard library only, no project path in the code, paths in `config/*.json`), one launcher `hogweave_cli.py`, INTERFACE.md, SPEC.md, MANUAL.md. Open: the family run itself (`run_hogweave.py`, gfcgraph) still reads the lane folders by absolute path.

**F2. Version names collide.** `hogweave 0.1.1` (L35), `hogweave 0.2.1` (WL65, a copy of 0.1.1 with three new modules), `hogweave_graph 0.2.0.dev0 (proposed, not assigned)` (WL58), `hogweave_export 0.1.1` (L93), `multispecies 0.1.0.dev0` (WL68). The author approved "HOGweave 0.2.0 for the integrated object graph, conditional on verification" (6 Dec), while 0.2.0 / 0.2.1 are in use for the levels step. Done: the portable layer says `0.3.0.dev0` and marks it a proposal; the levels copy with the two fixes of this review says 0.2.2. Open: author decision on the labels (question Q1).

**F3. Root rule: the code default is the reverse of the author's rule.** [METHOD NOT YET CORRECT] gfcgraph 0.7.x stores the groups identical under the loss-aware roots (`b4.CORE_ROOTS = min_dup_min_loss`) and runs the full root set as a sensitivity. The author's rule (29 Nov, confirmed 3 Dec): every fewest-duplication root, ties kept, is primary; loss-aware, midpoint and outgroup roots are sensitivity. Also seen: `process_tree` wrote the text "loss-aware roots" in every table whatever roots were passed. Done:
- `gfcgraph/b4.py`: `ROOT_RULES`, `root_rule(name)`, `root_set_label()`; `process_tree(..., **b4.root_rule("author_2026-11-29"))` runs the author's rule and the tables name the roots that were run. The default is unchanged, so no stored table changes (4 new tests; the planted-cell and reconcile suites pass on a scratch copy with the species-tree fixture: 65 of 66, the one error is a real-data fixture that is not in the repository).
- `hogweave_modules/rootrule.py`: when a B4 table is read for an export, a group that exists under the loss-aware roots but is `unresolved_by_root` under the full root set is not released as a group. On the NLR check run (not of record) the readings are: root-stable group 87, residual group 83, unresolved root-dependent 48 (13 of them stored as root-stable, 35 as residual), unresolved 3, not assessed 1,019 (1,240 copies).
Open: the switch of the default and the run for TRIM16-like and C-type lectin need the author's go (Q2). The reading here uses the full root set, a superset of the author's primary set, so it is [EXPERIMENTAL]: it can leave a copy unresolved that the author's set would group. The loss count still treats a copy missing from an annotation as a loss (request point 3; not changed).

**F4. Defect in hogweave 0.2.1, `hoglayer.Layer17.of_orthogroup`.** The gene list was read from the module constant `FOCAL` instead of the focal pair given to the class: with any other focal pair every protein got the state "not assigned to an orthogroup". The default run is not affected (it uses the default pair). Done: fixed, with a planted test (`tests/test_review_fixes.py`); the three input folders can be given by environment variables.

**F5. "HOG" means two things in the tables.** The 0.1.x tables call the tree group at the Gar-Mac ancestor "HOG"; 0.2.x separates the tree group, the reconstructed 17-species HOG (HOG17r) and the 7-species OrthoFinder HOG (HOG7). Done: the exports use the contract levels `tree_group`, `hog` and `orthogroup`, name the HOG source, and never merge the two sources. Open: the 0.1.x column names are unchanged.

**F6. HOG17r is an approximation.** [EXPERIMENTAL] On the 7-species run, where OrthoFinder's own HOG file exists, the rule puts 994 of 45,759 Gar + Mac genes (2.2 %) in another member set (29 of 365 genes of the NLR orthogroups, 7.9 %): WL65 external check, reproduced by its verifier. The N-level HOG files of the 17-species run were not found on disk. Kept as labelled.

**F7. Sequence-network components are not groups.** [METHOD NOT YET CORRECT] as a grouping level: the edge floor is a 1 % null, so one large component is expected (verifier finding of WL65). The component and community stay columns of the lookup table; the contract has no level for them and the export writes no feature for them.

**F8. What the earlier verifiers did not cover in 0.2.1.** `levels.py` was not reviewed line by line and the CTL cause text (finding F7 of checkpoint 1) was never seen on outputs because CTL was not rerun with 0.2.1. In this review `hoglayer.py` was read in full, `levels.py` in part (header, level values, default orthogroup pairs); `seqnet.py` was not read beyond its interface. No finding beyond F4.

**F9. Two model-transcript rules.** The NLR follow-up script `p5_domains_structure.py` takes the transcript with the longest raw CDS sum, ties to the lowest id; WL71 (`genearch`, the rule of Extended Data Fig. 19) takes the longest merged CDS, then the longest exon sum, then the smallest id. Four NLR records differ (request of WL65 to WL67, open). Done: `hogweave_modules/transcripts.py` implements the WL71 rule and writes the other reading beside it (`other_rule_transcript`, `rules_agree`). The follow-up script is unchanged (Q3).

**F10. Ids that embed coordinates.** Candidate-locus copy ids such as `Gar:wl06_h1:C_gar_LG01:5628294-5630347:+` carry numbers that differ from the row's `start` / `end` for 115 of 923 ids (finding B05 of WL90; not recounted here). Done: the exports never read a coordinate from an id (the cluster interval is the span of its member copies; ids are names). Open: the cause is not established in this review; reissuing ids changes outputs that other lanes read (CR-88-2, Q6).

**F11. Source of the copy interval.** Two catalogue genes carry another interval than the LiftOn gene (finding B06 of WL90). Done: the export has the column `interval_source` (evidence sources of the catalogue copy, from the B4 table). Open: the cause for the two genes was not examined.

**F12. Tests in the repository.** The L08 suite still has errors on the real-data fixtures that are left out of the repository by rule (13 at the first snapshot). The new suites need no such fixture, except two test classes of the IgH module that read the scan tables of the author's disks and are skipped when those are not found.

**F13. README state lines.** The README block written by `tools/sync_from_lanes.py` says that six lanes were copied while a round was running. This review did not resync those lanes and did not re-verify them.

**F14. Wording.** New code and documents use "not found" / "not assessed", never the other word; the source scan table uses the value `absent` in its `rss` column (a value of the input, not written by the module). A header text of `universe.py` (0.1.1) holds "discovery_source absent: ..."; left as it is in the lane copy.

## 3. What was merged or added

| item | where | state |
|---|---|---|
| hogweave 0.2.1 (levels, HOG17r / HOG7, seqnet, crosswalks, four kinds of checks, follow-up scripts, memory gate) | `lanes/WL65_hogweave_levels_0.2.1/code` | copied unchanged (commit 1), then F4 fix = 0.2.2 |
| run helpers of the B4 rebuild with the S02 tree | `lanes/WL65_hogweave_levels_0.2.1/code/lane_run_scripts_E` | copied unchanged |
| `hogweave_graph` (object graph, WL58 phase A) + 4 tests | `lanes/WL58_hogweave_graph_object_layer` | copied unchanged [EXPERIMENTAL] |
| root rule by name; labels follow the roots | `lanes/L08_copy_catalogue_hog_graph/code/gfcgraph/b4.py` | added; default unchanged |
| contract (ids, coordinates, states, table form) | `hogweave_modules/contract.py` | new [TESTED] |
| module interface and registry | `hogweave_modules/plugin.py`, `config/modules.json` | new [TESTED] |
| maturity labels | `hogweave_modules/maturity.py` | new |
| model-transcript rule; copy - transcript crosswalk | `hogweave_modules/transcripts.py` | new [TESTED] |
| root-rule reading | `hogweave_modules/rootrule.py` | new [EXPERIMENTAL] |
| exports: feature annotations, links, aggregation | `hogweave_modules/exports.py` | new [TESTED] (mechanics) |
| domain -> genome blocks; variant set files | `hogweave_modules/sets.py` | new [EXPERIMENTAL] |
| complex-locus grouping (generic) | `hogweave_modules/complexlocus.py` | new |
| IgH module | `hogweave_modules/igh.py`, `config/igh_fclahyb.json`, `config/igh_ms1_expected.json` | new, section 4 |
| multispecies module (WL68), as delivered on 8 Dec 04:58 | `lanes/WL68_multispecies_correspondence/code`, `docs/multispecies/` | copied unchanged, registered as `hogweave multispecies` |

## 4. The IgH module

**Reused from MS1 (review item R15), not redone:** the V / C calls of the germline scan (DIAMOND blastx of IMGT V-REGION and constant-domain proteins, realignment, recombination signal, F / ORF / P), the J scan, the locus rule (single linkage of V segments of one class within 500 kb; reported from three V segments), the one-to-one rule (reciprocal best hit of V proteins of at least 60 residues; identity over the longer protein), the roles of the constant regions (figure code of Extended Data Fig. 3) and the deletion table of the cohort.

**Added:** segment ids (`segment:<Hap>:<locus>|<type>|<contig>:<start0>-<end>`), 0-based half-open coordinates, loci recomputed and compared with the scan, order along the contig and in the 5'->3' direction, the arrangement of blocks per haplotype and its comparison, a state for every segment without a partner, contract tables, per-fish deletion genotypes per segment with missing states, four kinds of checks, POS- and NEG- controls.

**POS- regression (33 expected values, all reproduced from the scan tables):**

| quantity | Gar | Mac | place in MS1 |
|---|---|---|---|
| V segments in the IGH locus (F / ORF / P) | 373 (192 / 75 / 106) | 267 (156 / 47 / 64) | main text; Extended Data Table 5 |
| locus | LG16: 27.66-29.39 Mb, 1.73 Mb | LG10: 4.17-5.06 Mb, 0.89 Mb | Extended Data Table 5 |
| V segments of the class | 375 | 267 | table note |
| J segments / IGHM-like C regions at the locus | 8 / 3 | 6 / 3 | SI Note 8 |
| all classes: V (F / ORF / P); candidates not counted | 989 (522 / 282 / 185); 136 | 747 (403 / 232 / 112); 155 | main text; SI Note 8 |
| V proteins paired; one-to-one pairs; identity; rho; collinear chain | 326 and 240; 85; 0.926; 0.792; 41 (0.48) | | Extended Data Table 5; SI Note 9 |
| deletion calls over the Gar locus; depth-supported; overlapping V; V segments (F / ORF / P) | 66; 38; 10; 11 (3 / 3 / 5) | no cohort data | R15 numbers; combined drafts (taken out of MS1) |

The pair alignments were run again from the protein column (parasail): 85 of 85 stored pairs come back.

**NEG- controls:** class labels permuted over the counted V segments (200 permutations, seed 20261208): largest IGH locus 164 (Gar) and 109 (Mac) against 373 and 267 observed. Ranks permuted over the 85 pairs (1,000 permutations): largest rho 0.353 and chain 21 against 0.792 and 41. The same rule on another class (TRB) does not give the IgH numbers. A planted random order does not pass the order control.

**Arrangement (observation, [EXPERIMENTAL]):** along the contig, Gar LG16 reads V x19, partial Cmu (-) with its J, V x202, J and Cmu (+), V x152, six J and the Cmu-like region (+); Mac LG10 reads the same blocks in reverse order on the opposite strands (V x17, x133, x117). MS1 does not state this comparison; it is one assembly per haplotype and is not a statement about an inversion.

**Limits (kept from the source analysis):**
- D segments were not called: [METHOD NOT YET CORRECT] for any D count; the module writes the state "not assessed", never 0.
- No V subgroup or family rule exists in the source analysis; the nearest IMGT reference is a label (`reference_label`), not a group.
- Functional class is sequence-based (V-REGION and signal); leader, splice sites and expression were not assessed.
- The isotype of the 3' Cmu-like region is not assigned; no constant region had IGHD or IGHZ/IGHT as its best hit.
- J intervals are derived from scan position and length (may be 1 bp off on the minus strand).
- Per-fish data exist for deletion calls on the Gar frame only: 11 V segments have a per-fish value, 16 are LOW_SIGNAL (calls without depth support), 360 segments are NOT_ASSESSED (no call; presence per fish is not measured), 277 Mac segments are NOT_TESTABLE. A deletion genotype is not a copy number.
- The 896 kb and 444 kb distances of MS1 (Cmu to its partial copy) come from LiftOn gene coordinates and are not recomputed from the scan (not in the regression).

## 5. Tests on this branch

| suite | command (from) | result |
|---|---|---|
| portable layer | `python -B -X utf8 -W ignore -m unittest tests.test_modules` (repo root) | 39 pass, 64 s |
| selftest of every module | `python -B hogweave_cli.py selftest` | 23 planted checks pass |
| hogweave 0.2.2 levels | `tests.test_review_fixes tests.test_levels tests.test_followup tests.test_p5_p6` (`lanes/WL65_.../code`) | 39 pass, 17 s |
| root rule | `tests.test_root_rule_review` (`lanes/L08_.../code`) | 4 pass |
| B4 suites with the patched b4 | scratch copy + species-tree fixture | 65 of 66; 1 error = real-data fixture not in the repository |
| object graph | `unittest discover -s tests` (`lanes/WL58_...`) | 4 pass |
| multispecies | `unittest discover -s tests/multispecies` (`lanes/WL68_.../code`) | 37 pass, 12 s |
| IgH on the real tables | `hogweave igh build` | 48 checks pass (33 external known answer), 3 NEG- controls pass, 1 min 46 s |
| export on the NLR check run | `hogweave export annotate` | 7 checks pass; 1,240 copies, 4,071 features, 6,236 links |

Evidence folder: `D:\_WL_TOOLS_SUITE_2026-12-08\WL88\RESULTS\`.

## 6. Not done

- No run for TRIM16-like or C-type lectin under the author's root rule (needs the author's go).
- The four evidence layers per group and per alternative root (request of 3 Dec, point 2): only the columns that exist are carried (`microsynteny_vs_group`, locus); no new scoring.
- Repertoire work line: isoform-level InterPro harvest, transcript-aware variant annotation, the biological-annotation module and the family-function registry are specified there and not implemented here. Implemented: one copy counted once with its transcripts kept; domain positions mapped to genome blocks.
- Integrated upgrade (WL58): the domain layer B4, B5, B6 and the measurability phases are not started in that lane; `hogweave_graph` has no `hog`-at-node, `copy_slot` or `segment` level yet.
- Change requests of WL90 not done: CR-88-2 (reissue candidate ids), CR-88-4 as a `domains.tsv` of every copy (the mapping exists as `export map-domains`, tested on planted models only), CR-ALL-6 (VCF of features).
- Set files were not read by REGENIE, SAIGE-GENE, PLINK or GCTA in this lane.
- `tools/sync_from_lanes.py` was not rerun and has no rows for WL58 / WL65 / WL68 (they are on `D:` / `E:`); `SYNC_MANIFEST.tsv` does not list the new folders.
- An independent verifier has not tried to defeat the new code.

## 7. Open questions for the author

State on 8 Dec 2026 after the receipt: Q1 (versions), Q2 (root rule) and Q6 (candidate ids) are resolved and carried out or prepared (section 0). Q3, Q4, Q5 and Q7 are open.

- **Q1. Version labels.** Which label does the levels step keep (0.2.x is in use), which label does the object graph get (0.2.0 was approved for it), and is 0.3.0 acceptable for the portable layer with the IgH and multispecies modules?
- **Q2. Root rule.** May the default of gfcgraph be switched to the author's rule now, and may TRIM16-like and C-type lectin be run again under it? Until then the stored scheme is labelled [METHOD NOT YET CORRECT] and the exports apply the conservative reading.
- **Q3. Model transcript.** Is the rule of Extended Data Fig. 19 (longest CDS, longest exon sum, smallest id) the one rule for WL65, WL67 and WL71? Four NLR records change transcript.
- **Q4. IgH.** (a) Should D segments be called (a teleost D signal set is needed)? (b) The earlier capsule note marks the repaired 873-residue Mac Ighmu model as withdrawn, and MS1 Extended Data Fig. 3C shows it: which holds? (c) Is the mirror arrangement of the two loci wanted in a manuscript (it would need a check against the alignment)? (d) The cohort sentence says 216 fish; the genotype matrix has 226 columns: which cohort is meant?
- **Q5. NLR family definition** (GFC012 + GFC015) is still a proposal; the export of the NLR check run carries that statement.
- **Q6. Candidate ids with embedded coordinates:** keep as names, or reissue from the row at the next version?
- **Q7. Per-segment presence per fish for IgH** needs a new measurement (per-segment depth or k-mers on the CRAMs); KWeave excludes such loci from copy matching. Is it wanted?
