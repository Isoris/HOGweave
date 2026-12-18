# HOGweave

<!-- SYNC:BEGIN (written by tools/sync_from_lanes.py) -->
> **Snapshot.** This repository is a snapshot of the WL12 lane code taken on 2026-12-03 07:33 by `tools/sync_from_lanes.py`. The lanes under `F:\data\_WL_GFC_SD_closure_2026-11-29\` stay the working copies until the author decides otherwise. File-by-file provenance: `SYNC_MANIFEST.tsv`.
> **L08: snapshot taken while a fix round (or its verification) was running: resync before use (STATUS_verify_L08.md: state STARTED; code changed after the last status file).**
> **L21: snapshot taken while a fix round (or its verification) was running: resync before use (code changed after the last status file).**
> **L22: snapshot taken while a fix round (or its verification) was running: resync before use (code changed after the last status file).**
> **L35: snapshot taken while a fix round (or its verification) was running: resync before use (code changed after the last status file).**
> **L90: snapshot taken while a re-render round of the orthogroup-layer maps was running: resync before use (2026-12-02).**
> **L78: snapshot taken while the miniprot part was running: resync before use (2026-12-02).**
> **L93: fix round of 3 Dec 2026 finished (106 checks pass); independent verification running: resync after it.**
<!-- SYNC:END -->

<!-- DOI:BEGIN -->
**Citation and archive.** Version 0.1.1-pre was published on Zenodo on 3 Dec 2026 (publication date 2026-12-02): version DOI `10.5281/zenodo.24755046`, concept DOI `10.5281/zenodo.24755045` (all versions). The deposited archive was built from commit 073b74d. Citation metadata: `CITATION.cff`; Zenodo metadata: `.zenodo.json` and `docs/zenodo/`.
<!-- DOI:END -->

<!-- REVIEW:BEGIN -->
**Review branch `review-2026-12-08` (8 Dec 2026; not released, no tag, not in the Zenodo record).** Added on this branch:

| what | where | read first |
|---|---|---|
| one launcher: `python hogweave_cli.py modules / maturity / selftest / export / transcripts / igh / multispecies / plot` (and `family` since 18 Dec) | `hogweave_cli.py`, `hogweave_modules/` | `MANUAL.md` |
| inputs, outputs, ids, exports for GWAS / QTL tables, change requests of the integration lane | | `INTERFACE.md` |
| specification with the maturity table ([TESTED] / [EXPERIMENTAL] / [METHOD NOT YET CORRECT]) | `docs/MATURITY.tsv` | `SPEC.md` |
| findings of the review, tests, open author questions | | `REVIEW.md` |
| hogweave 0.2.x: levels and the explicit HOG layer (copy of the NLR lane, two review fixes) | `lanes/WL65_hogweave_levels_0.2.1/code` | |
| IgH module (segment-aware grouping of a complex locus; regression on the numbers of the first manuscript) | `hogweave_modules/igh.py`, `complexlocus.py`, `config/igh_*.json` | `INTERFACE.md` section 7 |
| multispecies module (lane WL68) | `lanes/WL68_multispecies_correspondence/code`, `docs/multispecies/` | |
| object graph (lane WL58) | `lanes/WL58_hogweave_graph_object_layer` | |
| gfcgraph 0.7.7: the author's root rule (every fewest-duplication root, ties kept; outgroup, loss-aware and midpoint roots as sensitivity) is the default of a B4 run; the earlier loss-aware scheme stays selectable by name | `lanes/L08_copy_catalogue_hog_graph/code/gfcgraph/b4.py`, `validation/b4_rebuilt_trees.py --root-rule` | `REVIEW.md` section 0.1 |
| B4 run of this branch on the lane data; comparison of two B4 run folders | `tools/run_b4_on_lane_data.py`, `tools/compare_b4_runs.py` | `MANUAL.md` section 3.1 |
| reissue of candidate copy ids with embedded coordinates (prepared; old ids as crosswalk aliases) | `hogweave_modules/reissue.py` | `INTERFACE.md` section 1 |

Tests of this branch: `python -B tests/run_package_tests.py MODULES WL65 WL58 WL68 L08root`. On this branch the rule "nothing in `lanes/` is edited in this repository" has exceptions, each named in `CHANGES.md` and protected from the sync by `keep_repo` in `tools/sync_from_lanes.py`: gfcgraph 0.7.7 (`gfcgraph/b4.py`, `gfcgraph/version.py`, two validation scripts, five test files), `hogweave/hoglayer.py`, `hogweave/__init__.py`, `hogweave/universe.py` and `run_hogweave.py` of the 0.2.x copy (0.2.2), `hogweave/universe.py` and `run_hogweave.py` of the 0.1.1 copy (record gate), and `hogweave_graph/__init__.py` (version label 0.2.0). B4 tables made before 8 Dec 2026 hold the loss-aware root scheme; they and every matrix, level table and figure built from them are labelled [METHOD NOT YET CORRECT]. The rerun under the author's rule is on `E:\_WL88_HOGweave_rootrule_2026-12-08\` ([EXPERIMENTAL]; no downstream table is built from it yet).
<!-- REVIEW:END -->

<!-- WL142:BEGIN -->
**Branch `feat/integration-wl142-2026-12-18` (18 Dec 2026; not released, no tag).** One version of HOGweave: the launcher version printed by
`python -B hogweave_cli.py --help` (0.3.0.dev0); 0.1.1-pre is the published record of 3 Dec 2026 and keeps its name until a release; the
components keep their own version strings (table in `MANUAL.md` section 11.1). Added: the family run as launcher commands for any declared
unit table (`hogweave_cli.py family units | catalogue | import-b4 | levels | clusters | compare-clusters | trees | export | run`, MANUAL
section 3), the identity guard on every launcher command (MANUAL section 3.4), a planted B4 run folder (`tests/fixtures/b4_planted`).
The lane script `run_hogweave.py` stays for the stored runs. What runs on a clone alone: MANUAL section 11.2. Tests of 18 Dec 2026:
portable layer 144 OK, self-test 37 checks, L19 35 OK, WL65 41 OK, L08 345 run (22 failures and errors, all in real-data or lane-folder
classes), WL58 4 OK, WL68 38 OK, L08root 12 OK; `docs/TEST_RESULTS_2026-12-18.tsv`.
<!-- WL142:END -->

**HOGweave = "Evolutionary and genomic characterization of multicopy gene-family clusters".**

It integrates sequence similarity, orthogroups (OGs), hierarchical orthogroups (HOGs) and microsynteny to recover overlooked
gene copies, characterize mixed evolutionary lineages within physical clusters, compare cluster composition between species,
and identify diagnostic sequences for later population analysis. Unpublished research code.

**What it is not.** It is not a general-purpose orthology inference tool: OrthoFinder and GENESPACE provide the infrastructure.
It does not hold population genomics (CRAM k-mers, PAV, inversion arrangements): that work reuses the copy identifiers
downstream. The k-mer code it calls (`aamultik`) lives in the sister repository **KWeave**.

| Tool | Purpose |
|---|---|
| SatChain | Satellite DNA architecture |
| HOGweave | OG/HOG integration, copy recovery and physical cluster characterization |
| KWeave | Multi-k similarity, containment and diagnostic marker discovery |

## Method in pictures

![Eight steps, from copies to clusters](docs/method_figures/method_eight_steps.png)

Explanation, numbers and limits: [docs/method_figures](docs/method_figures/README.md).

## Layout

| path | role |
|---|---|
| `lanes/<lane folder>/code/` | one package per lane, copied unchanged from `F:\data\_WL_GFC_SD_closure_2026-11-29\<lane folder>\code\` |
| `tools/sync_from_lanes.py` | the copy step: one table (lane -> destination, include / exclude), `--dry-run`, writes `SYNC_MANIFEST.tsv` |
| `tests/run_package_tests.py` | runs each package's own test command in its folder, one at a time; writes `docs/TEST_RESULTS_<date>.tsv` |
| `SYNC_MANIFEST.tsv` | every copied file: source path, repo path, sha256, source mtime, lane, package version, note |
| `docs/` | `ABSOLUTE_PATHS.md`, `PRE_PUBLICATION_CHECK.md`, `TEST_RESULTS_<date>.tsv` |
| `docs/dev_evidence/` | evidence of each development step (author rule, 1 Dec 2026): receipts, verifier reports, test outputs, planted / NEG- / POS- control and regression tables, each under 1 MB, copied by the sync; figures listed by lane path in `INDEX.md` |

Why `lanes/<lane folder>/code/`: the packages find each other by the lane folder names. Examples: the L19 tests open
`../../L08_copy_catalogue_hog_graph/code`; `fc10/config.py` takes the work-lane root as two folders above its lane. Keeping
the lane folder names one level apart keeps these relative imports and every `unittest discover -s tests` working without
editing a line. Package and module names are unchanged.

## Components

State of the snapshot of 3 Dec 2026, copied from the lane receipts and ledger (`LEDGER.tsv` of WL12); nothing here is upgraded.
"Check run" = run on real data with a CHECK / TEST label. Since then: the export of record RECORD_L14_T1_17taxa_gfc071_2026-12-01
(3 Dec) exists; gfcgraph is 0.7.7 (author root rule, 8 Dec); the per-item maturity labels are in `docs/MATURITY.tsv` and SPEC.md
section 8, and they hold where this table differs. Current versions: MANUAL.md section 11.1.

| package | lane of origin | version | what it does | state (from the receipts) |
|---|---|---|---|---|
| `gfcgraph` (+ `gfc_graph.py`, `validation/`) | L08 copy catalogue + HOG graph | 0.7.1 at the snapshot; 0.7.7 on the review branch | physical-copy catalogue (LiftOn, BRAKER3, miniprot, candidates); typed family / OG / HOG graph, views R1-R7, invariant gate; evidence adapter; tree import, reconciliation and nested HOGs; stability; OG-relationship network; B4 per-copy assignment | tested on fixtures; bounded validation on TRIM and C-type lectin cuts; B4 check runs only; no run of record. Fix round 0.7.1 finished about 07:10 (lane: 266 tests OK); the Opus verifier was still running at the snapshot |
| `gfcrank` (+ `run_fc04.py`) | L19 F-C04 rank-first clusters | 0.1.0 | rank-first gene-family cluster and tandem-array caller; rank-gap x minimum-size sweep; known-array and shuffle controls; legacy crosswalk | 35 tests; sweep on the pre-freeze copy universe (check run); no rule chosen (author decisions AD042 / AD043) |
| `fc05_controls` (+ `run_fc05_controls.py`) | L20 F-C05 correspondence controls | no version string | correspondence controls: planted relocation / swap (POS-), shuffled partners (NEG-), tolerance sweep | run on fixtures, on the legacy W32 calls and on the F-C04 calls; not of record |
| `gfcarch` (+ `gfc_arch.py`, `tools/`) | L21 F-C09 cluster architecture | no version string | unsupervised internal architecture of gene clusters: class paths, modules, periodicity, fingerprints, clustering or continuum, controls | 38 tests, self-test 30 checks; first runs on 4 cluster tables; receipt: "not validation, no number of record"; an additions round was running at the snapshot |
| `fc10` (+ `fc10_microsynteny.py`, `fc10_fig3c.py`) | L22 F-C10 microsynteny glyphs | 0.3.0 (lane state file; no version string in code) | data layer, renderer and audit of the comparative microsynteny figure with a HOG glyph per copy (Fig. 3C facet, gallery) | 54 fixture tests (fix round 1 Dec); gallery and candidate facets on check runs; no main example chosen |
| `hogweave` (+ `run_hogweave.py`, `run_gfc09.py`, `controls.py`, `regressions.py`) | L35 HOGweave matrices + network | hogweave 0.1.0 (2026-12-01) | cluster x OG / HOG matrices, group x cluster occupancy, typed cluster network, shared / species-only / unresolved, T = M + U + D + R, discordance flags, GFC-09 decomposition | 66 tests; pilot TRIM + C-type lectin on four B4 check folders (label CHECK); fix round of 1 Dec finished 06:43, not re-checked by the verifier; coordinator scripts were still being added at the snapshot |
| `l28_*.py` scripts | L28 duplication age | no version string | speciation-bracketed duplication ages from the reconciled trees; NEG- / POS- controls; figure | run on TEST trees only; no unit tests |
| `l18_*.py` scripts | L18 HOG network figures | no version string | drawing of the TRIM / C-type lectin network figures from the L08 `og_network` tables | figures drawn 30 Nov; drawing only; no unit tests |

## Tests

Each package keeps its own tests and is tested from its own folder (commands from the lanes' `RESUME_STATE.md`):

```text
cd lanes/L08_copy_catalogue_hog_graph/code          python -B -W error -m unittest discover -s tests ; python -B gfc_graph.py
                                                    (needs aamultik: PYTHONPATH=../../../../KWeave/lanes/L07_multik_protein_matcher/code)
cd lanes/L19_FC04_rank_first_clusters/code          python -B -W error -m unittest discover -s tests
cd lanes/L20_FC05_correspondence_controls/code      python -m unittest -v tests.test_fc05_controls
cd lanes/L21_FC09_cluster_architecture/code         python -B -W error -m unittest discover -s tests ; python -B gfc_arch.py
cd lanes/L22_FC10_microsynteny_hog_glyphs/code      python -B -m unittest discover -s tests
cd lanes/L35_HOGweave_cluster_matrices_network/code python -B -W ignore -m unittest tests.test_core tests.test_integration tests.test_fixround -v
```

Or all of them, one after the other: `python -B tests/run_package_tests.py` (or name lanes: `... L19 L21`). Results from this
repository copy: `docs/TEST_RESULTS_2026-12-01.tsv`. 

Run from this copy on 2026-12-01 (one at a time): L19 35 OK; L20 17 OK; L21 38 OK + self-test 30 of 30; L22 54 OK; L35 66 OK;
L08 244 run, 13 errors, 1 skipped, all 13 errors on the excluded real-data fixtures, self-test passed. L28 and L18 have no
unit tests.

## Inputs expected

Python 3.11 with numpy, pandas, scipy, matplotlib, networkx (the lanes ran on Windows, Python 3.11.9). The production
commands read the WL12 lane tables (copy catalogue, OrthoFinder orthogroups / HOGs, GENESPACE W32 tables, IQ-TREE trees of
L14, LiftOn / BRAKER3 / miniprot GFF3 of fClaHyb v1.0.2) from the author's disks. Synthetic fixtures for the tests are in
each package's `fixtures/` or tests.

## Limits

- **Portable layer, lane packages not yet**: the launcher and `hogweave_modules` (every command of `hogweave_cli.py`, including the
  family run) run on a clone (MANUAL.md section 11.2). The lane packages are not portable yet: 182 lines in 44 files hold absolute paths (`F:\`, `D:\`), listed in `docs/ABSOLUTE_PATHS.md`. Some
  packages import a sibling lane by absolute path (L20 -> L08, L35 -> L08 / L19 / L22 / L20, L28 -> L08), so on this machine
  those imports still reach the lane folders, not this copy. Example: the L35 tests above imported `gfcgraph` from the L08
  lane folder, not from `lanes/L08...` of this repository.
- **Real-data fixtures left out** (cuts of the unpublished assemblies: annotation, protein sequences, trees): the L08 tests
  that read `fixtures/family_trim`, `family_ctl`, `family_chitinase`, `real_layout` fail or skip here. See
  `docs/PRE_PUBLICATION_CHECK.md`.
- At the snapshot of 3 Dec no component had a run of record; the export of record of 3 Dec and the review-branch labels are described in SPEC.md and docs/MATURITY.tsv.

## Provenance

Lanes of WL12 (`F:\data\_WL_GFC_SD_closure_2026-11-29\`), written 29 Nov - 1 Dec 2026 by the coding workers of the
gene-family-cluster closure; receipts in each lane folder (`RECEIPT_*.md`, `RESULTS\RECEIPT_*.md`). Names fixed by the author
on 1 Dec 2026 (HOGweave, KWeave). Licence: MIT (`LICENSE`), as SatChain.
