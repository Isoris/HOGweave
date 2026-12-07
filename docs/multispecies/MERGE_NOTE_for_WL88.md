# Merge note for WL88: the multispecies module of HOGweave

From lane WL68, 8 Dec 2026. The module was built outside the HOGweave repository, so that it does not collide with the review branch. Nothing in `F:\data\HOGweave` was edited.

## 1. Files

Source folder: `D:\_WL_multispecies_haplotype_correspondence_2026-12-07\hogweave_multispecies\` (local git repository, one commit history of its own).

| path | role |
|---|---|
| `multispecies/__init__.py` | name, module version (`0.1.0.dev0`), evidence kind, coordinate base |
| `multispecies/tree.py` | labelled species tree, MRCA, node paths |
| `multispecies/hogs.py` | OrthoFinder N-level HOG tables (gene to HOG at every node) |
| `multispecies/genespace.py` | GENESPACE pangene tables and the id crosswalk (rule AD015) |
| `multispecies/engine.py` | the build: copies, slots, states, tables, sqlite |
| `multispecies/query.py` | queries by gene id, by interval, partners |
| `multispecies/exports.py` | contract tables, feature annotation, set files, variant annotation |
| `multispecies/controls.py` | POS- / NEG- controls, invariants, locus validation tables |
| `multispecies/cli.py`, `__main__.py` | command line |
| `hogweave_multispecies.py` | launcher (`python hogweave_multispecies.py <command>`) |
| `config/fclahyb_17sp.json` | paths file for fClaHyb (the code holds no project path) |
| `tests/multispecies/fixture.py`, `test_multispecies.py` | planted fixture and 33 tests |
| `INTERFACE.md`, `SPEC.md`, `MANUAL.md` (+ `MANUAL.pdf`), `COMMON_SPEC_SECTION_HOGweave_multispecies.md`, `METHOD_CARD_DRAFT.md` | documents |

## 2. Where it goes in HOGweave

The repository keeps one package per lane under `lanes/<lane folder>/code/`. Proposed place, same pattern:

```text
lanes/WL68_multispecies_correspondence/code/multispecies/        <- the package, unchanged
lanes/WL68_multispecies_correspondence/code/hogweave_multispecies.py
lanes/WL68_multispecies_correspondence/code/config/fclahyb_17sp.json
lanes/WL68_multispecies_correspondence/code/tests/multispecies/  <- fixture.py, test_multispecies.py
docs/multispecies/                                               <- INTERFACE.md, SPEC.md, MANUAL.md, MANUAL.pdf
```

- The package imports only itself and the standard library. It imports no other HOGweave package, so its place in the tree is free.
- The test file finds the package two folders above itself (`tests/multispecies/` -> code folder). Keep `tests/multispecies/` beside `multispecies/`.
- `tools/sync_from_lanes.py` copies from `F:\data\_WL_GFC_SD_closure_2026-11-29\`. This lane is on `D:`, so add one row for it or copy by hand; your choice.

## 3. Entry points

- `python -m multispecies <command>` from the code folder. Commands: `build`, `query`, `export`, `annotate-variants`.
- For a `hogweave` top-level parser: `from multispecies.cli import add_subparser; add_subparser(subparsers)` gives `hogweave multispecies <command>`. The repository has no single `hogweave` console entry today (packages are started as `python -m hogweave_export`, `run_hogweave.py`); a test (`test_subparser_hook`) shows the hook working under a parser named `hogweave`.
- Python API: `multispecies.engine.Build(cfg).run().write(out_dir)`, `multispecies.query.Correspondence(db)`, `multispecies.exports.export(...)`, `multispecies.exports.annotate_variants(...)`.

## 4. Dependencies

- Python 3.11, standard library only (`sqlite3`, `gzip`, `json`, `argparse`, `bisect`, `array`).
- No WSL, no GENESPACE run, no OrthoFinder run: the module reads their existing tables.
- Optional at test time: `F:\data\WeaveSuite` on disk. One test compares the export columns, id prefixes and the adapter mapping `MULTISPECIES_SLOTS` with the contract; it is skipped when the contract cannot be imported.
- Inputs of the fClaHyb run (all read only): see `config/fclahyb_17sp.json`.

## 5. Test commands

```text
cd <code folder>
python -B -W error -m unittest discover -s tests/multispecies -v          # 33 tests, about 15 s
python -m multispecies build --config config/fclahyb_17sp.json --controls --validate
python -m multispecies export --db <out>/correspondence.sqlite --out <out>/export --genomes Gar,Mac
```

Line for `tests/run_package_tests.py`, if you add the lane there: folder `lanes/WL68_multispecies_correspondence/code`, command `python -B -W error -m unittest discover -s tests/multispecies`.

## 6. Points to decide at the merge

1. **Version label.** The module says `multispecies 0.1.0.dev0` and writes no HOGweave version (open author question on the 0.2.0 label, WL58.Q9 against the WL65 use).
2. **Coordinate base.** The tables of this module are 0-based half-open (the contract base). The `hogweave_export` tables are 1-based closed. The module reads `copies.tsv` as 1-based closed and converts once. If HOGweave wants one base in all of its tables, the conversion point is `engine.Build.write` and `exports.export`.
3. **Object graph.** The new levels (`hog` at a named node, `copy_slot`) and the genome / assembly / haplotype / phase-status columns are not in `hogweave_graph/objects.py` (WL58). The module does not patch that file. The contract of WeaveSuite already lists both levels.
4. **Family and cluster columns.** They are joined from `tables/copies.tsv` of the run of record (path in the configuration). When the HOGweave tables change, only the configuration changes.
5. **Scheme of record.** A slot has evidence kind `lineage_proposal`. It must stay outside `reconcile.set_scheme_of_record` (decision AD001: the reconciled ML tree is the primary HOG scheme).
6. **IgH module.** Not touched here. V and C segment genes of the annotation have no protein in the 17-species run, so they come out `NOT_TESTABLE`; the IgH module can link its segments to the same `copy` ids.
