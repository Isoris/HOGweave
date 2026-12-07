# HOGweave: review of 8 Dec 2026 (lane WL88, branch `review-2026-12-08`)

Reviewer: coding agent of lane WL88. Start state: master 0f28677 (the commit behind the published record 10.5281/zenodo.24755046).
Nothing was pushed, tagged or sent to Zenodo. No tree was built and no WSL step was run; the existing trees and tables were reused.

Maturity labels used below (author rule of 8 Dec): [TESTED], [EXPERIMENTAL], [METHOD NOT YET CORRECT]. The full table is printed by
`python hogweave_cli.py maturity`.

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

- **Q1. Version labels.** Which label does the levels step keep (0.2.x is in use), which label does the object graph get (0.2.0 was approved for it), and is 0.3.0 acceptable for the portable layer with the IgH and multispecies modules?
- **Q2. Root rule.** May the default of gfcgraph be switched to the author's rule now, and may TRIM16-like and C-type lectin be run again under it? Until then the stored scheme is labelled [METHOD NOT YET CORRECT] and the exports apply the conservative reading.
- **Q3. Model transcript.** Is the rule of Extended Data Fig. 19 (longest CDS, longest exon sum, smallest id) the one rule for WL65, WL67 and WL71? Four NLR records change transcript.
- **Q4. IgH.** (a) Should D segments be called (a teleost D signal set is needed)? (b) The earlier capsule note marks the repaired 873-residue Mac Ighmu model as withdrawn, and MS1 Extended Data Fig. 3C shows it: which holds? (c) Is the mirror arrangement of the two loci wanted in a manuscript (it would need a check against the alignment)? (d) The cohort sentence says 216 fish; the genotype matrix has 226 columns: which cohort is meant?
- **Q5. NLR family definition** (GFC012 + GFC015) is still a proposal; the export of the NLR check run carries that statement.
- **Q6. Candidate ids with embedded coordinates:** keep as names, or reissue from the row at the next version?
- **Q7. Per-segment presence per fish for IgH** needs a new measurement (per-segment depth or k-mers on the CRAMs); KWeave excludes such loci from copy matching. Is it wanted?
