# CHANGES: HOGweave

Each entry = one sync from the WL12 lanes (`tools/sync_from_lanes.py`). File-by-file provenance with sha256: `SYNC_MANIFEST.tsv`.
The code is copied unchanged; nothing in `lanes/` is edited in this repository.

## 2026-12-01: initial snapshot

- Packages: `gfcgraph` 0.7.1 (L08), `gfcrank` 0.1.0 (L19), `fc05_controls` (L20), `gfcarch` (L21), `fc10` 0.3.0 per lane
  state file (L22), `hogweave` 0.1.0 (L35), L28 duplication-age scripts, L18 network-figure scripts.
- Left out: L08 real-data fixtures (`fixtures/family_trim`, `family_ctl`, `family_chitinase`, `real_layout`: cuts of the
  unpublished assemblies), backup files (`*.bak*`), caches, RESULTS.
- Final sync 07:40: L08 after its fix round 0.7.1 (verifier still running); L35 after its fix round (06:43), with
  coordinator scripts still being added; L21 while an additions round was running. All three: resync before use.
- `docs/dev_evidence/`: 101 small evidence files (receipts, verifier reports, test outputs, control tables) + `INDEX.md`.
- Tests run from this copy: `docs/TEST_RESULTS_2026-12-01.tsv`.
