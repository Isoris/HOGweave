# Pre-publication check: HOGweave (2026-12-01)

Scope: every file of this repository before the first commit. Patterns searched in the copied code: API keys, tokens,
passwords, `secret =`, GitHub / AWS / OpenAI key shapes, bearer tokens, e-mail addresses (all also refused by
`tools/sync_from_lanes.py`), personal names, fish / sample identifiers (`CGA###`, `CMA###`, `CFU###`, `SRR` / `ERR` /
`SAMN` accessions, `CG_M`, `CM_F`), sequence files and long nucleotide strings (60+ bases), genome coordinates.

## Findings

| check | result | action |
|---|---|---|
| keys, tokens, passwords, bearer strings | none found | none |
| e-mail addresses | none in the code; the repository-local git config holds the author's address, as SatChain | none (git metadata, same as SatChain) |
| personal names | none in the code (the author name is in `LICENSE` and the git config, as SatChain) | none |
| fish / sample identifiers | none found | none |
| sequence data | L08 `fixtures/family_trim/proteins.cut.faa`, `family_ctl/proteins.cut.faa`: protein sequences cut from the unpublished assemblies | **excluded** |
| real annotation and trees | L08 `fixtures/family_trim`, `family_ctl`, `family_chitinase`, `real_layout`: GFF3 cuts of the LiftOn / BRAKER3 / miniprot annotation of fClaHyb, candidate tables, domain tables, IQ-TREE trees, OrthoFinder / GENESPACE cuts; their `SOURCES*.tsv` name the author's disk paths | **excluded** (92 files, about 6.3 MB) |
| long nucleotide strings in code | none (60+ bases) | none |
| genome coordinates of the unpublished assemblies | written as test cases or example loci in 9 files: `L08 tests/test_gfcgraph.py`, `tests/test_long_alignment.py`, `tests/test_review_defects.py`, `validation/b2_family_repertoire.py`, `L19 run_fc04.py`, `L22 fc10/config.py`, `L35 run_hogweave.py`, `tests/test_integration.py`, `L18 l18_common.py` | kept (single loci, no sequence); the author decides before the repository is made public |
| development evidence (`docs/dev_evidence/`, 101 files, 2.2 MB) | receipts, verifier reports, test outputs, control tables: no keys, e-mails, fish ids or sequences found; they cite gene ids, family names, CHECK numbers and the author's disk paths | kept (unpublished results in text form: keep the repository private) |
| absolute paths | 182 lines in 44 files (`docs/ABSOLUTE_PATHS.md`): they reveal the author's folder layout, no credentials | kept; to be turned into settings before a public release |
| files over 5 MB | none (largest copied file under 1 MB) | none |
| backups | `L28 l28_lib.py.bak_before_L08_fixround_2026-12-01` | excluded (`*.bak*`) |

## Consequence of the exclusions

The L08 tests that read the excluded fixtures (`tests/test_b4.py`, `test_family_cuts.py`, `test_gfcgraph.py`,
`test_integrate.py`, `test_review_defects.py`) and the validation scripts `b1`, `b2`, `b4`, `cut_*` cannot run from this copy
as they are. The lanes keep the fixtures. If the author wants these tests inside the repository, the choice is: keep the
fixtures out of git and fetch them from the lane (or Zenodo) before testing, or add them after the paper is out.

## Before "Publish repository" in GitHub Desktop

Keep the GitHub repository **private** until the paper is published. Before making it public: the genome-coordinate test
cases above, the absolute paths, and the excluded fixtures need a decision.
