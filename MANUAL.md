# HOGweave: manual

Branch `review-2026-12-08`, 8 Dec 2026. What each command does, what it needs, what it writes. Specification: SPEC.md. Ids and tables: INTERFACE.md.

## 1. Requirements

- Python 3.11. The portable layer (`hogweave_modules`, `hogweave_cli.py`) needs the standard library only; `parasail` is used by the IgH pairing step when it is installed (without it the stored pair table is read); `psutil` gives the memory gate.
- The lane packages need numpy, pandas, scipy, matplotlib, networkx; the levels step also needs python-igraph and the KWeave package `aamultik`.
- Memory: every command of the portable layer waits until 1,200 MB are free (`--min-free-mb`). Run one command at a time on a 16 GB machine.

## 2. First steps

```text
cd F:\data\HOGweave
python -B hogweave_cli.py modules        # export, igh, transcripts, multispecies: state "loaded"
python -B hogweave_cli.py selftest       # planted checks, no project data
python -B hogweave_cli.py maturity       # one label per step, export and feature
```

Every command prints its maturity label. A step labelled [METHOD NOT YET CORRECT] prints a caution on the error stream, and its files open with a caution line: do not use their numbers as results.

## 3. A family run (levels table)

The family run is started from its lane folder, not from the launcher. It reads an existing B4 run folder (trees are not built here).

```text
cd lanes\WL65_hogweave_levels_0.2.1\code
python -B -X utf8 gate.py 1200 30 <log prefix> . run_hogweave.py --run-dir <B4 run folder> --families NLR --out <bulk folder> --summary-out <summary folder>
```

- `--run-dir` names the B4 run (it holds `B4_end_to_end_<FAM>.tsv`). `--families TRIM,CTL` is the default.
- `--no-levels` skips the levels step; `--og-pairs OGa:OGb` names orthogroup pairs for the pair tests; `--scratch` names the scratch folder.
- Outputs (prefix `levels_`): `per_copy` (the lookup table: copy id, gene id, coordinates, every level), `focal_node_verification`, `network_nodes`, `network_components_by_k`, `network_community_runs`, `crosswalk_long`, `crosswalk_summary`, `orthogroup_pair_tests`, `orthogroup_species_composition`, `HOG17r_rule_external_check`, `checks`. A failure of the levels step leaves the base tables and writes `levels_NOT_PRODUCED.txt`.
- Paths of the OrthoFinder runs and the species tree: environment variables `HOGWEAVE_OF17`, `HOGWEAVE_OF7`, `HOGWEAVE_ASTRAL17`; gene cache: `HOGWEAVE_GENE_CACHE`.
- Root rule of a B4 run (gfcgraph 0.7.7): the default is the author's rule (every fewest-duplication root, ties kept; the outgroup, loss-aware and midpoint roots are run as sensitivity roots). `validation/b4_rebuilt_trees.py --root-rule H19_loss_aware_2026-12-01` runs the earlier loss-aware scheme for a comparison. A run folder names its rule in `B4_run_info_<FAM>.json` (`root_rule`, `root_set`) and in every scheme id.

### 3.1 B4 run of this repository on the lane data

The family cuts and subset tables are in the lane folder, not in the repository. `tools/run_b4_on_lane_data.py` runs the gfcgraph of this branch on them without editing the lane copy: it first checks, file by file, that the lane copy and the repository copy differ only in the files of the 0.7.6 change, then imports the package from the lane folder with those files taken from the repository.

```text
python -B -X utf8 tools/run_b4_on_lane_data.py --scratch E:/<run>/scratch -- --trees-dir "D:\_WL_tree_rebuild_TRIM_CTL_2026-11-29\b4_trees" --family TRIM --label <label> --out-root E:/<run>/B4 --root-rule author_2026-11-29
python -B tools/compare_b4_runs.py --a <stored run folder> --b E:/<run>/B4/<label> --family TRIM --label-a "stored scheme" --label-b "rerun" --out E:/<run>/compare
```

About 7 to 13 min per family (one python process, existing trees, no tree inference). `--out-root` is required, so nothing is written into the lane folder. `compare_b4_runs.py` compares groups as member sets and writes counts, state transitions, the changed copies and the groups of each run.

## 4. Exports

### 4.1 Feature annotations

```text
python -B -X utf8 hogweave_cli.py export annotate --levels <levels_per_copy.tsv> --b4 <B4_end_to_end_FAM.tsv> --domains <domain rows> --family NLR --out <dir>
```

Writes `features.tsv`, `links.tsv`, `crosswalk.tsv`, `feature_annotation.tsv`, `sets/<level>.tsv`, `CHECKS.tsv`, `EXPORT_MANIFEST.tsv`. With `--b4` the tree-group columns follow the rule "unresolved over loss-minimised groups" and the column `interval_source` is filled. `--hog-source HOG7` takes the 7-species HOG as the `hog` column (default HOG17r); `--domain-databases Pfam,SMART` chooses the databases.

Read the output: `tree_group_reading` says whether a copy is in a root-stable group, in a residual group, unresolved because its group depends on the root, unresolved, or not assessed. The command prints the tally.

### 4.2 Domains on the genome

```text
python -B hogweave_cli.py export map-domains --features <dir>/features.tsv --gff Gar=<Gar.gff3> --gff Mac=<Mac.gff3> --out <dir>/features_domains_mapped.tsv
```

Each domain row gets the CDS blocks of the model transcript of its gene (`attributes.blocks`) and the outer span. A domain whose range ends beyond the CDS keeps its reason in `coordinate_note`. Use it only when the scanned protein is the protein of the model transcript.

### 4.3 Variant set files

```text
python -B hogweave_cli.py export sets --variants <cohort.vcf.gz> --features <features.tsv> --links <links.tsv> --out <dir> [--levels domain,copy,gene,hog,family]
```

Writes `variant_feature.tsv`, `set_names.tsv`, `regenie/<level>.setlist`, `regenie/annotations.tsv`, `regenie/masks.txt`, `saige/<level>.group`, `plink/<level>.set`. One set = one feature; one annotation = one level. Variant names are `<contig>:<pos>:<ref>:<alt>`; give `--variant-name-column` when the genotype file names its variants in another way.

### 4.4 Aggregating per-fish values

```text
python -B hogweave_cli.py export aggregate --values <values.tsv> --links <links.tsv> --out <group_values.tsv> [--stat sum|mean] [--levels gene,cluster,hog,family]
```

A group gets a number only when every member copy has one for that fish. Otherwise the state is `NOT_ASSESSED`, the reason counts the members per state, and the partial number is in `raw_value`.

### 4.5 Reissue of candidate ids (prepared)

```text
python -B -X utf8 hogweave_cli.py export reissue-ids --copies <tables/copies.tsv> --out <dir> [--expect-candidates 923 --expect-differing 115]
python -B -X utf8 hogweave_cli.py export annotate --levels ... --id-aliases <dir>/copy_id_reissue_plan.tsv --out <dir2>
```

The first command changes no table: it lists the candidate ids whose embedded coordinates differ from their row, the new id of each, and the alias rows for the crosswalk. The second writes an export with the new ids; `copy_id` keeps the stored id.

### 4.6 Source records and gene-model interval of every copy

```text
python -B -X utf8 hogweave_cli.py export source-records --copies <tables/copies.tsv> --family-inputs TRIM=<family input folder> --family-inputs CTL=<family input folder> --annotation Gar=<gff3> --annotation Mac=<gff3> --out <dir> [--dry-run]
```

Use it before any measurement of overlap, gaps or nesting. The command rebuilds the catalogue of each family unit in memory from its input folder (folder of `Gar.lifton.cut.gff3`, `L13_candidates.cut.tsv`, ...; the TRIM and CTL folders are not in this repository) and attaches records only to copies that come back with the same id, contig, interval and strand; every other row gets a state in words and the command ends with exit code 1. copies.tsv is never written. Output is 0-based half-open; copies.tsv is 1-based closed. `low` / `high` are the smaller and larger coordinate, not 5' and 3'.

### 4.7 Up and down

```text
python -B hogweave_cli.py export members --links <links.tsv> --feature orthogroup:OG0000412 --level copy
```

## 5. Model transcripts

```text
python -B hogweave_cli.py transcripts model --gff <annotation.gff3> --haplotype Gar --out <dir>
```

`model_transcripts.tsv`: one row per gene (one copy) with the model transcript, the rule step that decided (`decided_by`), CDS and exon lengths, and the transcript another rule would take (`other_rule_transcript`, `rules_agree`). `copy_transcript_crosswalk.tsv`: every transcript of every copy.

## 6. IgH module

```text
python -B -X utf8 hogweave_cli.py igh build --config config/igh_fclahyb.json --out <dir>
```

About 2 min. Reads the germline scan tables named in the configuration; writes the tables of INTERFACE.md, section 7. The command prints the summary numbers, every check with its kind and the NEG- controls, and returns 1 when a check or a control does not pass.

- Expected numbers: `config/igh_ms1_expected.json` (each with its place in manuscript MS1). A changed scan table that no longer gives these numbers makes the run fail on purpose.
- Another complex family or another assembly: copy the configuration, change the paths, the class, `locus_pairs`, `c_roles` and the expected file. Table columns needed: V calls `hap chrom start end strand cls best_ref functionality segment locus rss protein`; C calls `hap chrom start end strand cls gene bits`; J calls `hap region chrom pos strand length best_IMGT_IGHJ`; deletion calls `id s e size n00 n01 n11 D01 nV depth_supported`; genotype matrix `CHROM POS END ID SVLEN <fish>...`.
- D segments are not called. Functional class is sequence-based. One assembly per haplotype.

## 7. Multispecies module

`python -B hogweave_cli.py multispecies build --config lanes/WL68_multispecies_correspondence/code/config/fclahyb_17sp.json --out <dir> --controls --validate`, then `query`, `export`, `annotate-variants`. Manual of the module: `docs/multispecies/MANUAL.md`.

## 7a. Plotting module `plot` (locus maps, alluvials, array paths) [EXPERIMENTAL]

House style of the locus figures of MS2 (Arial, 6 / 6.5 / 8 pt, Gar blue `#2f7fc1`, Mac red `#d9482f`, mm from the top-left,
1200 dpi PNG + vector PDF). Data come in as tables; the plot computes nothing from sequence or annotation. Every page also writes
`<out>_VALUES_SHOWN.tsv` (every number and item drawn) and, for locus maps, `<out>_AUDIT.tsv` (what was not drawn, and why).
Coordinates 0-based half-open. `matplotlib` is imported only when a page is drawn.

```text
python -B -X utf8 hogweave_cli.py plot locusmap    --spec PAGE.json --out BASE [--dpi 1200]
python -B -X utf8 hogweave_cli.py plot check-links --links LINKS.tsv --registry evidence_registry.tsv
python -B -X utf8 hogweave_cli.py plot alluvial    --members M.tsv --title T --out BASE [--gar-locus LG02 --gar-span 2.65 ...]
python -B -X utf8 hogweave_cli.py plot arraypath   --loci L.tsv --paths P.tsv --copies C.tsv --metrics M.json [--elements E.tsv] --out BASE
```

**Locus map** (`hogweave_modules/locusmap.py`). A page spec (JSON) holds `width_mm`, `height_mm`, `banners`, `tables`
(paths, relative to the spec), `gene_classes` (colour, key, fill, tall), `link_styles`, `panels` (letter, title, subtitle, left,
top, width, tracks) and `legend`. Tracks: `track_id, haplotype, contig, start0, end, reversed, label, ticks`, an inset is a track
with `parent`, and a track with `kind: values` draws a value series (`of` = the track it aligns to). Tables:

| table | columns |
|---|---|
| genes | `track_id`?, `haplotype, contig, start0, end, strand, gene_class` [, `label, label_kind, strip`] |
| links | `link_id, link_type, evidence_kind, evidence, evidence_source, source_row` [, `evidence_md5`], `a_haplotype, a_contig, a_start0, a_end, b_haplotype, b_contig, b_start0, b_end` [, `category`, `panel`] |
| outlines / zones / marks | interval rows with `kind` (sd, gap, gap_bar, edge) or a zone label |
| values | `track_id, pos, value` |

**Links are drawn only from registered sequence or synteny evidence (allow-list provenance).** `evidence_kind` must be one of
`protein_one_to_one_synteny, protein_one_to_one, sequence_alignment, segment_alignment, gene_tree_group, genespace_synteny,
kmer_anchor`. `evidence_source` must name a run of the evidence registry (spec key `evidence_registry`, a TSV relative to the
spec) by its `run_id` or its path. Registry columns: `run_id, path, md5, evidence_kinds, layout, a_haplotype, a_contig, a_start, a_end,
b_haplotype, b_contig, b_start, b_end, start_base` (`layout` rows or keyvalue; the eight end fields name source columns; `=text`
is a literal, allowed for haplotype and contig only, never for start or end; `start_base` 0 or 1). The registry file must exist and match its md5; the run must declare the link's kind; the link's two ends
(haplotype, contig, start, end; either orientation) must equal the two ends of source row `source_row` (1-based data row; not needed for a keyvalue source); an
optional `evidence_md5` must equal the registered md5. A field without a header is refused. Otherwise `LinkEvidenceError` and
the page is not drawn. The guard rests on provenance, not on words: words that often mark a name join (gene name, symbol, locus
tag, accession, GeneID, same gene, LOC ids) are listed as `link text warning` rows in `<out>_AUDIT.tsv`, never refused; a
registered source whose column names look like gene name / symbol / LOC columns, whose values look like LOC ids, or whose two id
columns are equal on a row gives a `source warning` row (never a refusal). What
the guard cannot show: that a registered table is itself evidence; registering a table is the caller's statement of that.
Every link row not drawn is listed in `<out>_AUDIT.tsv` (check `link not drawn`, with the end that lies outside the windows). A row of any table
with a `panel` value belongs to that panel only. The link type is written in the legend. Genes are never matched by name, symbol or identifier (author rule of
9 Dec 2026); a gene colour by partner chromosome must come from an evidence table supplied by the caller.

**Alluvial** (`alluvial.py`, the look of Supplementary Fig. S-R3): one thin line per member from its genomic rank to a slot of
its tree group; group colour = copy-number state (equal teal; more in *C. gariepinus* blue; more in *C. macrocephalus* red; one
cluster only orange; outside the trees grey). Input `haplotype, rank (or start0), group`; the group is the membership written by
the tree step. `--reverse auto` draws the *C. macrocephalus* order reversed when the Spearman correlation (ties averaged) of the
mean group positions is negative; the value is written in the VALUES_SHOWN header. The standalone command draws the state key
below the panel and writes `_AUDIT.tsv` (members outside the trees: tick, no line).

**Array path** (`arraypath.py`, Supplementary Fig. S-R13 A-E; writes `_AUDIT.tsv`: path distance not defined when one species has
no usable element, violins not drawn below 5 copies, values beyond an axis, cells averaged per pixel, density sampling): class path per array (one cell per element; class in both
species teal, one species its colour, no usable sequence grey; a tick for an element without a counterpart), path distance
(total, excess) and paired per-species violins of any per-copy metric (dot median, line IQR, `n=k` below 5 copies). Generic for
tandem gene arrays and tandem repeat arrays. The copy-versus-consensus diagram is in ArchWeave (`archweave.suite copydiagram`).

Tests: `python -B -X utf8 -m unittest tests.test_plot -v` (32 tests, under 10 s).

## 8. Adding a module

1. Write a Python module with `add_subparser(subparsers)`; give `NAME`, `VERSION`, `CONTRACT`, `LEVELS_WRITTEN` and the maturity rows.
2. Add one entry to `config/modules.json`: `"<name>": {"path": "<folder, relative to the repository>", "entry": "<module>"}`.
3. Write the files of INTERFACE.md, section 5, with `hogweave_modules.contract.write_tsv` (or `maturity.Writer`, which adds the maturity lines and the manifest).
4. `python -B hogweave_cli.py modules` must show the module as "loaded".

## 9. Tests

```text
python -B -X utf8 -W ignore -m unittest tests.test_modules                 # 43 tests, about 1 min
python -B -X utf8 -W ignore -m unittest tests.test_srcrecords              # 18 tests, about 10 s
python -B tests/run_package_tests.py MODULES WL65 WL58 WL68 L08root        # the suites of this branch, one at a time
```

The classes named REAL read the scan tables of the author's disks and are skipped when those are not found.

## 10. Troubleshooting

| what is seen | cause | what to do |
|---|---|---|
| `memory gate: ... waiting` | under 1,200 MB free | wait; the command starts by itself; it stops nothing |
| a module is listed "not loaded" | its folder or entry in `config/modules.json` is not found | correct the entry; the other modules still run |
| `levels_NOT_PRODUCED.txt` | an input of the levels step was not found | the file names it; the base tables are kept |
| IgH check FAIL with "external known answer" | the scan tables differ from those behind MS1 | compare the table dates; do not edit the expected file to make it pass |
| a group has `NOT_ASSESSED` after `aggregate` | a member copy has no value for that fish | read `missing_reason`; the partial number is in `raw_value` |
