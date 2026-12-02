# CHANGES: HOGweave

Each entry = one sync from the WL12 lanes (`tools/sync_from_lanes.py`). File-by-file provenance with sha256: `SYNC_MANIFEST.tsv`.
The code is copied unchanged; nothing in `lanes/` is edited in this repository.

## 2026-12-02: second sync

- Resynced after the fix rounds of 1 Dec: L08 (`gfcgraph`, state on disk 0.7.5 after lane L64; the run of record stays 0.7.1),
  L21 additions round, L22 (`fc10` 0.3.1), L35 (`hogweave` 0.1.1, fix round 2), L28 controls.
- New lanes in the sync table: L14 (tree rebuild scripts), L58 (family as a parameter: notes and scripts), L64 (fix scripts and
  the final checks of gfcgraph 0.7.5: 348 tests, T1 regression 28 of 28 tables), L86 (locus-level sign tests), L88 (Supplementary
  tree figures: display root, collapsed clades, split rule), L90 (locus maps with the tree-group layer, compact TRIM16-like panel,
  orthogroup-layer maps of all cluster classes, check runs on two new families with a lane copy of gfcgraph 0.7.3), L78 (CAFE5 and
  miniprot scripts), L91 (CAFE figures).
- Snapshots taken while a round was running (resync before use): L90 (re-render of the orthogroup-layer maps), L78 (miniprot part).
- Not in the repository by rule: RESULTS, figures (PDF / PNG), real-data fixtures, files over 5 MB. Figures and result tables are
  listed in `docs/dev_evidence/` where a lane has receipts; a standard output layout (one folder per family, component and
  cluster, with whole-run tables) is planned as the next step.
- Counts of this sync: 180 new files, 33 changed, 0 removed (`SYNC_MANIFEST.tsv`, 478 rows).

## 2026-12-01: initial snapshot

- Packages: `gfcgraph` 0.7.1 (L08), `gfcrank` 0.1.0 (L19), `fc05_controls` (L20), `gfcarch` (L21), `fc10` 0.3.0 per lane
  state file (L22), `hogweave` 0.1.0 (L35), L28 duplication-age scripts, L18 network-figure scripts.
- Left out: L08 real-data fixtures (`fixtures/family_trim`, `family_ctl`, `family_chitinase`, `real_layout`: cuts of the
  unpublished assemblies), backup files (`*.bak*`), caches, RESULTS.
- Final sync 07:40: L08 after its fix round 0.7.1 (verifier still running); L35 after its fix round (06:43), with
  coordinator scripts still being added; L21 while an additions round was running. All three: resync before use.
- `docs/dev_evidence/`: 101 small evidence files (receipts, verifier reports, test outputs, control tables) + `INDEX.md`.
- Tests run from this copy: `docs/TEST_RESULTS_2026-12-01.tsv`.
