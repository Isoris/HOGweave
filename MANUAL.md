# HOGweave: manual

Branch `review-2026-12-08`, 8 Dec 2026; family run, guard route and reference section added on `feat/integration-wl142-2026-12-18` (18 Dec 2026). What each command does, what it needs, what it writes. Specification: SPEC.md. Ids and tables: INTERFACE.md.

## 1. Requirements

- Python 3.11. The portable layer (`hogweave_modules`, `hogweave_cli.py`) needs the standard library only; `parasail` is used by the IgH pairing step when it is installed (without it the stored pair table is read); `psutil` gives the memory gate.
- The lane packages need numpy, pandas, scipy, matplotlib, networkx; the levels step also needs python-igraph and the KWeave package `aamultik`.
- Memory: every command of the portable layer waits until 1,200 MB are free (`--min-free-mb`). Run one command at a time on a 16 GB machine.

## 2. First steps

```text
cd F:\data\HOGweave
python -B hogweave_cli.py modules        # export, family, igh, multispecies, plot, transcripts: state "loaded"
python -B hogweave_cli.py selftest       # planted checks, no project data (37 checks on 18 Dec 2026)
python -B hogweave_cli.py maturity       # one label per step, export and feature
```

Every command prints its maturity label. A step labelled [METHOD NOT YET CORRECT] prints a caution on the error stream, and its files open with a caution line: do not use their numbers as results.

## 3. The family run (launcher command `family`) [lane WL142, 18 Dec 2026]

The family run is a launcher command for ANY declared unit table; it replaces the lane script for new runs. Every step is one
command with stated inputs and outputs, prints its maturity label, writes the provenance line, `# coordinates: 0-based half-open`
and `# guard: <mark>` in every table, and `GUARD_MANIFEST_<step>.json` beside them (section 3.4).

```text
python -B -X utf8 hogweave_cli.py family units      --units U.tsv --out OUT
python -B -X utf8 hogweave_cli.py family catalogue  --units U.tsv --round 0 --model lifton=Gar=<Gar.gff3> --model lifton=Mac=<Mac.gff3> --out OUT
python -B -X utf8 hogweave_cli.py family levels     --catalogue OUT/catalogue.tsv --level orthogroup=<OG.tsv> --level hog=<HOG.tsv> --out OUT
python -B -X utf8 hogweave_cli.py family clusters   --catalogue OUT/catalogue.tsv --gap 500000 --min-members 3 [--exclude-intervals MASK.bed] [--anchors A.tsv] --out OUT
python -B -X utf8 hogweave_cli.py family trees      --catalogue OUT/catalogue.tsv --b4-dir <B4 run folder> --family <FAM> --b4-coordinates "1-based closed" --out OUT
python -B -X utf8 hogweave_cli.py family export     --run-dir OUT
python -B -X utf8 hogweave_cli.py family run        --config run.json --out OUT          # all steps in order; RUN_RECORD.tsv
python -B -X utf8 hogweave_cli.py family import-b4  --b4-dir <B4 run folder> --family <FAM> --b4-coordinates "1-based closed" --out OUT     # regression reader
python -B -X utf8 hogweave_cli.py family compare-clusters --clusters OUT/clusters.tsv --members OUT/cluster_members.tsv --record <table> --record-coordinates "1-based closed" ... --out OUT/compare
```

**Unit table** (the only way a family enters): `unit_id`, `copy_id` (`<Hap>:<record id>`), `membership_basis` (`<kind>:<id>`;
kinds `orthogroup`, `n0_group`, `n0_architecture`, `sequence_network`, `domain_architecture`, `tree`, `recovered_by_query`,
`collapse_row`). A label is never a basis: `legacy_label:` and `stored_unit:` rows are refused unless `--allow-label-seeded`
is given, and then every output says "label-seeded: parity and regression only". Free text, a copy id without a haplotype and a
copy listed twice in one unit are refused (exit code 3); nothing is repaired. Copies are joined by the copy id only, never by a name.

| step | reads | writes | maturity |
|---|---|---|---|
| `units` | unit table | `units_checked.tsv` (with the identity columns of the guard), `units_refused.tsv` | [TESTED] |
| `catalogue --round 0` | unit table; model sources `--model SOURCE=HAP=GFF3` in the order of preference (gene, pseudogene, ncRNA_gene, transposable_element_gene lines; ID without `--id-prefix`, default `gene-`, = record id) | `catalogue.tsv` (one row per copy: interval, layer, source record, file md5, model transcript by the rule of section 5, identity columns), `not_in_model_source.tsv` | [EXPERIMENTAL] |
| `catalogue --round N` (N >= 1) | `--previous` catalogue, `--recovered` intervals (`copy_id, unit_id, contig, start0 or start, end, strand, query_set_id`, base stated) | the catalogue of round N; the loop never removes a copy | [EXPERIMENTAL] |
| `import-b4` | a stored B4 run folder (section 3.3) | `units.tsv` (basis `stored_unit:`), `catalogue.tsv`, `level_orthogroup.tsv`, `level_hog.tsv` | [TESTED] |
| `levels` | catalogue; long tables `copy_id, group` per level (`orthogroup`, `hog`, `network`) | `levels.tsv`: a copy without a group has a state text (`not assessed: ...`, `not found: ...`), never a group and never 0 | [TESTED] |
| `clusters` | catalogue (or `--units`), `--exclude-intervals` BED, `--anchors` (`copy_a, copy_b, evidence, dependency_class`) | `clusters.tsv`, `cluster_members.tsv`, `copies_outside_clusters.tsv` (state `single`, `below minimum`, `excluded: ...`), `loci.tsv`, `components.tsv` (only with anchors), `outputs_not_produced.tsv` | [TESTED] |
| `compare-clusters` | the new call and a table of record (wide: members in one column; long: `--record-members`) | `cluster_parity.tsv`, `cluster_parity_summary.tsv`; exit 1 when one cluster differs | [TESTED] |
| `trees` | catalogue, a given B4 folder (trees are not built here) | `tree_groups.tsv`: every catalogue copy has a row (group and kind, or the state with its reason) | [EXPERIMENTAL] |
| `export` | the run folder | `export/features.tsv`, `links.tsv`, `crosswalk.tsv`, `feature_annotation.tsv` (relations as in section 4.1) | [TESTED] |
| `run` | `run.json` (keys `units`, `models` [{source, haplotype, gff3}], `round`, `allow_label_seeded`, `import_b4`, `levels`, `clusters` {gap, min_members, locus_merge_gap, locus_clusters, exclude_intervals, anchors}, `trees`, `guard_config`) | every file above, `RUN_RECORD.tsv` (step, command, exit code, seconds, maturity, guard mark); stops at the first failing step | [EXPERIMENTAL] |

**Cluster rule** (the rule of record, `gfcrank.legacy_gap_clusters`, ported to 0-based half-open): per unit and haplotype, copies
sorted by contig, start, end, id; a new run starts on another contig or when `start0 - running maximum end > --gap` (bases between
them); a run with at least `--min-members` distinct intervals is a cluster (`--min-counts ids` counts copy ids instead, the behaviour
before 18 Dec; on the table of record both give the same 652 clusters); copies at identical coordinates are listed in
`identical_interval_members` and `n_distinct_intervals` stands beside `n_members`; a catalogue that lists one copy id twice is refused;
ids `<unit>_<Hap>_C<nn>`, numbered by size, then contig, then start. Tables, MANIFEST and GUARD_MANIFEST carry one guard mark; a step
that asks the guard for no object is RAW / UNBOUND.
**Locus** = cluster spans merged per haplotype when they overlap or lie within `--locus-merge-gap`; `--locus-clusters largest` uses the
largest cluster per unit and haplotype; `--locus-units FILE` (column `unit_id`) or `--locus-units-on-every-haplotype` restrict the units.
**Components** only from anchors: an anchor with `dependency_class` circular (through transferred records or equal gene ids) is never used;
without `--anchors` no component is called (positional anchors are item MS03).

Parity (COMPUTED 18 Dec 2026): the W33 membership of the 140 old labels as a label-seeded unit table, catalogue round 0 from the
LiftOn GFF3 and the v1.0.2 mask give 652 clusters (Gar 350, Mac 302), 652 of 652 equal in members and span to the cluster table of
record, and 489 loci. The 264 largest clusters of the 132 labels merged within 100 kb give 228 loci; the manuscript prints 230, which
no merge gap between 0 and 500 kb gives (240 at 0, 231 at 50 kb, 228 at 100 kb) {data version: the printed number is older than the
cluster table of 3 Dec; its producer is not found}. The TRIM and C-type lectin runs from the stored folder of record reproduce
38 / 38 and 43 / 43 unit clusters and, per copy, cluster, orthogroup and tree group of the export of record (572 and 715 copies).

What the family run cannot do without new inputs: build trees (item MS09; `trees` reads a given folder), call matched clusters without
anchors (MS03), fill the network column without a KWeave `aamultik` run, choose between two gene models of one locus (MS02), and build
the units themselves (MS05).

### 3.2 The lane family run (hogweave 0.2.2, for the stored runs)

The run of the stored tables is the lane script; it is not started by the launcher.

```text
cd lanes\WL65_hogweave_levels_0.2.1\code
python -B -X utf8 gate.py 1200 30 <log prefix> . run_hogweave.py --run-dir <B4 run folder> --families NLR --out <bulk folder> --summary-out <summary folder>
```

- `gate.py <min free MB> <max wait min> <log prefix> <workdir> <script> [args ...]` is a memory gate for ONE python process: it waits
  (polled every 20 s, at most `<max wait min>` minutes) until `<min free MB>` are free and no WSL machine is busy (`GATE_WAIT_WSL=0`
  switches that off), then runs `<script>` with the same interpreter and `-B -X utf8` in `<workdir>`, writes stdout / stderr to
  `<log prefix>.stdout.txt` / `.stderr.txt` and records the pid and the peak working set. Exit code 3 when the memory never frees. It never stops another process. Needs `psutil`.
- `run_hogweave.py` without arguments runs the check folder `L14_CHECK_T1_17taxa_2026-12-01` for TRIM and CTL and labels every output CHECK.
  `--run-dir` names the B4 run (it holds `B4_end_to_end_<FAM>.tsv`); `--families TRIM,CTL` is the default; `--of-record` labels the outputs
  RECORD and is refused for test / check folders; `--date` sets the date in the file names (default today); `--no-rank` skips the rank-first
  sensitivity views; `--no-levels` skips the levels step; `--og-pairs OGa:OGb` names orthogroup pairs for the pair tests; `--scratch` names the scratch folder.
- Outputs of the levels step (prefix `levels_`): `per_copy` (the lookup table: copy id, gene id, coordinates, every level), `focal_node_verification`, `network_nodes`, `network_components_by_k`, `network_community_runs`, `crosswalk_long`, `crosswalk_summary`, `orthogroup_pair_tests`, `orthogroup_species_composition`, `HOG17r_rule_external_check`, `checks`. A failure of the levels step leaves the base tables and writes `levels_NOT_PRODUCED.txt`.
  Columns of `levels_per_copy` read by `export annotate` (from `exports.build`; 1-based closed): required `copy_id, gene_id, hap, chrom, start, end`; read when present
  `strand, count_eligible (yes / no), membership_state, copy_class, description, family, panel_protein_id, subset, community, component, OG, HOG17r, HOG17r_kind, HOG7, HOG7_kind,
  locus, locus_kind, locus_n_members, locus_component, tree_group, tree_group_kind, tree_group_level`.
- Outputs of the matrix and network step, one file per product `<product>_<FAM>_<label>_<run>_<date>.tsv`:

| product | one row per | columns |
|---|---|---|
| `locus_membership` (O1) | eligible copy x view | `copy_id, hap, chrom, start, end, strand, view_id, view, view_preset, locus_rule, R4_locus, R4_locus_kind, R4_n_members, R4_physical_locus, rank_all, R5_component, R5_state, R5_component_W32_only, R5_component_oto_only, MUDR, dispersed_with_positional_relation, evidence, W32_cluster_ids, W32_n_hits, L22_locus_pair_id, copy_class, membership_state, annotated, OG, OG_revised, HOG, HOG_kind, HOG_parent_N0, residual_class, tree_axis, assignment_state, assignment_cause` |
| `cluster_correspondence` (O2) | typed positional edge between two cluster loci, or an unmatched cluster locus | `view, locus_a, locus_b, hap_a, hap_b, evidence_type, source, support_metric, value, orientation, method_version, uncertainty, component_id, component_multiplicity, component_shape, component_id_W32_only, component_id_oto_only, verdict, verdict_reason` |
| `cluster_network_nodes` (O7) | locus of a view | `view, node, node_kind, hap, chrom, start, end, n_copies, component_id, r5_state, composition_HOG, composition_OG, n_unresolved_HOG, unresolved_fraction_HOG, W32_cluster_ids, residual_groups_HOG, n_residual_groups_HOG` |
| `cluster_network_edges` (O7) | positional or shared-composition edge | `view, edge_type, node_a, node_b, evidence_type, support, orientation, multiplicity, state, shared_groups, n_shared, jaccard, source` |
| `matrix_sizes` | view x stage x level | `view, stage, level, rows, cluster_rows, group_columns, residual_group_columns, residual_class_columns` (the wide cluster x group matrices are in the folder `wide/`) |
| `group_locus_occupancy_summary` | view x stage x level x haplotype x group class x measure | `view, stage, level, hap, group_class, measure, n_groups, median, q1, q3, min, max, mean, sd, called, tested` |
| also | | `ACCEPTANCE`, `ACCEPTANCE_by_check_kind`, `pilot_summary`, `cluster_network`, `cluster_components_summary`, `copies_outside_count_eligible_views`, `neighbour_windows`, `network_edge_classes`, `NEG_occupancy_label_shuffle`, `species_only_tally_two_candidate_definitions`, `GFC09_*` (spatial decomposition T = M + U + D + R: M matched, U unmatched with a callable absence (0 by decision), D dispersed, R remainder) |

- Paths of the OrthoFinder runs and the species tree: environment variables `HOGWEAVE_OF17`, `HOGWEAVE_OF7`, `HOGWEAVE_ASTRAL17`; gene cache: `HOGWEAVE_GENE_CACHE`.
- Root rule of a B4 run (gfcgraph 0.7.7): the default is the author's rule (every fewest-duplication root, ties kept; the outgroup, loss-aware and midpoint roots are run as sensitivity roots). `validation/b4_rebuilt_trees.py --root-rule H19_loss_aware_2026-12-01` runs the earlier loss-aware scheme for a comparison. A run folder names its rule in `B4_run_info_<FAM>.json` (`root_rule`, `root_set`) and in every scheme id.

### 3.3 B4 tree folder and B4 run folder

**Tree folder** (input of `validation/b4_rebuilt_trees.py --trees-dir DIR`): per phylogenetic subset `<subset_id>*.treefile` (IQ-TREE
ML tree; leaves = the leaf ids of the subset FASTA; two support values per branch, SH-aLRT / UFBoot) and optionally `<subset_id>*.contree`
(UFBoot consensus, read with UFBoot >= 95 only) and `<prefix>.iqtree` (report, read for the substitution model when the tree file beside
it has the md5 of the tree read; else `not_recorded`). The leaf ids are mapped to copies through the subset leaf map of the family cut
(`subsets/` of the b2 step); a leaf id outside the map stops the run. The family cuts and subset tables of TRIM and C-type lectin are lane
data and are not in this repository, so the full B4 command cannot be repeated from a clone; the B4 core (root ensemble, nested groups,
stored scheme, stability, figure data) is repeated from a clone on the synthetic tree of `lanes/L08_copy_catalogue_hog_graph/code/fixtures`
(`python -B -W error -m unittest tests.test_b4` in that folder).

**Run folder** (output of B4, input of `family import-b4` and `family trees`): `B4_end_to_end_<FAM>.tsv` (one row per catalogue copy;
1-based closed; read columns: `copy_id, hap, chrom, start, end, strand, membership_state, excluded_interval, copy_class,
evidence_sources, original_orthogroup, hog_7sp_N2, subset_id, leaf_id, group, group_kind, group_N0, assignment_state, assignment_cause,
reason_code, tree_state`), `B4_copy_states_<FAM>.tsv` (same states, read first when present), `B4_run_info_<FAM>.json`
(`gfcgraph_version`, `root_rule`, `root_set`), and the tables `B4_copies, B4_trees, B4_views, B4_stability_groups, B4_group_provenance,
B4_level_assessability, B4_root_set_sensitivity, B4_residual_scopes, B4_scheme_comparison_at_nodes, B4_figure_leaves, B4_figure_nodes,
B4_figure_colour_keys`. A planted run folder with these columns: `tests/fixtures/b4_planted/` (answers in `tests/test_family.py`).
`family trees` writes the groups of a folder older than gfcgraph 0.7.6 with the caution [METHOD NOT YET CORRECT].

### 3.4 Identity guard on every command

Every command of the launcher passes the guard of WeaveSuite through `hogweave_modules/weaveguard.py` (a byte copy of
`weavesuite/bridge.py`; WeaveSuite MANUAL section 8). The `family` steps and `plot tiptracks` ask the guard before writing; every
other command is checked after it ran (`hogweave_modules/guardroute.py`): the copy ids of the tables it wrote (`copy_id`,
`object_key`, feature ids of level copy) go to the guard in one call and `GUARD_MANIFEST_<command>.json` stands beside the outputs.
Configuration: `--guard-config weave_guard.json` (top-level option, or per `family` step), else `WEAVE_GUARD_CONFIG`, else a
`weave_guard.json` above the working or the output folder; `none` = no guard. The file needs the key `weavesuite` (folder of the
WeaveSuite package) besides the `nameweave` block. Marks: IDENTITY BOUND; RAW / UNBOUND (an object without an identity answer, or no
configuration: publication blocked, exit code unchanged); NO OBJECTS (the command wrote no table with a key column). Exempt:
`modules`, `maturity`, `selftest`, `plot check-links` (no biological object written). Copies without a registry object (recovered
intervals, BRAKER3 records) stay `not found`, so a family run with them is RAW / UNBOUND until item MS01 gives them objects.

### 3.5 B4 run of this repository on the lane data

The family cuts and subset tables are in the lane folder, not in the repository. `tools/run_b4_on_lane_data.py` runs the gfcgraph of this branch on them without editing the lane copy: it first checks, file by file, that the lane copy and the repository copy differ only in the files of the 0.7.6 change, then imports the package from the lane folder with those files taken from the repository.

```text
python -B -X utf8 tools/run_b4_on_lane_data.py --scratch E:/<run>/scratch -- --trees-dir "D:\_WL_tree_rebuild_TRIM_CTL_2026-11-29\b4_trees" --family TRIM --label <label> --out-root E:/<run>/B4 --root-rule author_2026-11-29
python -B tools/compare_b4_runs.py --a <stored run folder> --b E:/<run>/B4/<label> --family TRIM --label-a "stored scheme" --label-b "rerun" --out E:/<run>/compare
```

About 7 to 13 min per family (one python process, existing trees, no tree inference). `--out-root` is required, so nothing is written into the lane folder. `compare_b4_runs.py` compares groups as member sets and writes counts, state transitions, the changed copies and the groups of each run.

### 3.6 Commands ported from lane code (lane WL142, item MS25, 18 Dec 2026)

These `family` commands hold methods that existed only as lane scripts. Each one takes the declared unit table (section 3) and level
columns; no family label, species, chromosome name or path is in the code. Every one writes, by default (PORT_RULES rule 11):

- the scope line: "two haplotypes of one individual" unless `--scope` declares a cohort or a second assembly;
- the sampling line from `--sampling` (table `what`, `value`), else "sampling not declared";
- locus confounders per copy: `length_bp`; `gc_fraction`, `gap_bases_window` and `dist_contig_end_bp` with `--genome HAP=FASTA`;
  `repeat_share` with `--repeats HAP=BED`; `gene_density_per_mb` with `--genes HAP=GFF3|BED`; `annotation_source` from the catalogue
  (the model source; the one that matters most when the records of one haplotype are transfers from the other). A missing input gives
  `not assessed: <input>`; declared confounders come from `--confounders` (keyed by copy_id; a copy missing there reads `not declared`);
  none declared -> "confounders not declared" in the header;
- a `*_stratified.tsv`: the counts raw and in every stratum of every confounder (numeric ones in `--confounder-bins` quantile bins), side by
  side, and a `*_confounder_association.tsv` (descriptive; no test);
- the unresolved / not-assessed count beside every resolved count.

Common options: `--out`, `--guard-config`, `--allow-label-seeded` (as the other `family` steps: GUARD_MANIFEST_<step>.json, maturity line).

#### 3.6.1 `family subfamilies` (port of WL52, s10 layer 1) [EXPERIMENTAL]

One subfamily source per run; two given are refused:

```text
python -B -X utf8 hogweave_cli.py family subfamilies --units U.tsv --catalogue RUN/catalogue.tsv --levels RUN/levels.tsv --tree-groups RUN/tree_groups.tsv --out SUB
python -B -X utf8 hogweave_cli.py family subfamilies --units U.tsv --reference-tree REF.nwk --leaf-map LEAVES.tsv --references REFS.tsv --outgroup-class OUTGROUP --architecture ARCH.tsv --class-requires REQ.tsv --out SUB
python -B -X utf8 hogweave_cli.py family subfamilies --units U.tsv --declared D.tsv --declared-col subfamily --out SUB
```

- `--tree-groups`: the tree group is the subfamily; a residual group is `unresolved: residual group`; one tree-group scheme (the
  gfcgraph version of the provenance line, or `--scheme-col`) per run, mixed schemes refused.
- `--reference-tree`: rule R1-R2 of WL52: root on the edge above the `--outgroup-class` clade (or above `--outgroup-fallback-leaf` when
  that class is not monophyletic); per copy leaf the first ancestor with a reference; deeper than `--max-clade-fraction` (0.5) of the
  leaves -> unresolved; support (`--support-index` of an `a/b` label) below `--min-support` (0.80) -> unresolved; references of one
  declared class -> that class. The class is a column of the reference table, never a name compared by the code.
- `--architecture` + `--class-requires`: tokens (accessions) compared whole; consistent / differs / not assessable; evidence tier
  `tree + architecture`, `tree only`, `sequence-similarity candidate (no branch position)` (with `--placement`), `none`.
- `subfamily_by_level.tsv` marks a subfamily that spans several orthogroups / HOGs / units, or a group that holds several subfamilies
  (a label such as an old "TRIM16-like" can cut across orthogroups and tree groups; the tables show it instead of assuming a family).
- Not ported: the member hypothesis of WL52 (product names); the C-type lectin architecture groups of WL52 (keywords over domain names)
  enter as a `--declared` column made upstream.

#### 3.6.2 `family repertoire` (port of WL54, CTL-01) [EXPERIMENTAL]

```text
python -B -X utf8 hogweave_cli.py family repertoire --units U.tsv --catalogue RUN/catalogue.tsv --tree-groups RUN/tree_groups.tsv --set locus=LOCUS.tsv --set-col locus=drawn --set panel=PANEL.tsv --set-join panel=interval --set-coordinates "panel=1-based closed" --placement PLACEMENT.tsv --protein-ids PROTEINS.faa --out REP
```

- A set joins by `copy_id` (default) or by the exact interval (`haplotype, contig, start|start0, end`; the base must be stated in the table
  or by `--set-coordinates`); `--set-filter NAME=COL=VALUE` keeps one value; `--set-col` carries columns.
- Placement tier T1-T8 from the tree-group table (one scheme) and the placement table (`copy_id, placed_margin, above_floor,
  placement_state`); T1-T3 count as grouped, the rest is written beside them.
- `reason_absent_from_set` is built from states (catalogue layer, protein record, tier), never from labels.
- `repertoire_nesting.tsv`: containment of the unit and every set (equal / inside / overlap / disjoint).

#### 3.6.3 `family dup-ages` (port of L28 / WL12) [EXPERIMENTAL]

```text
python -B -X utf8 hogweave_cli.py family dup-ages --units U.tsv --catalogue RUN/catalogue.tsv --species-tree SP.nwk --split-node N12 --genome-species Gar=Clarias_gariepinus --genome-species Mac=Clarias_macrocephalus --leaf-map LEAVES.tsv --trees-dir TREES --tree-glob "{subset}_17taxa_T1.treefile" --roots min_dup,min_dup_min_loss,midpoint,outgroup:Trichomycterus_rosablanca --root-sets full,loss_aware --calibration CAL.tsv --genes Gar=Gar.gff3 --genes Mac=Mac.gff3 --out AGES
```

- Every gene tree (`--leaf-map`: `subset_id, leaf_id, species, copy_id`; trees from `--trees-dir` + `--tree-glob` or `--tree SUBSET=FILE`) is
  reconciled with the declared species tree (named internal nodes) under the root ensemble `--roots`; a clade called duplication or
  unresolved in one reading is a node row. Per root set (`--root-sets`: `full` every reading, `min_dup` every fewest-duplication root,
  `loss_aware` min_dup_min_loss + outgroup, `midpoint`; reported side by side) the state is BRACKETED / ONE_SIDED_TIP / ONE_SIDED_ROOT
  (supported duplication in every reading, one mapped node M) or UNRESOLVED_SUPPORT / UNRESOLVED_ROOT.
- Bracket: after the speciation at parent(M), before the speciation at M; age class relative to `--split-node` and the genomes of
  `--genome-species`; NOT_ASSESSABLE when the split is not sampled in the tree. All ages are CANDIDATE ages.
- A date is printed only beside its bracket: with `--calibration` (`node, age_ma` or `age_min_ma, age_max_ma`, `source`) a stable node gets
  "candidate: between X and Y Ma (after A, before B)" and the source; without it "no calibration declared".
- Organisation (with `--catalogue`; `--genes` for intervening genes, `--regions`, `--sd-groups`, `--positional-pairs`, `--pair-ds`): closest
  same-genome pair across the children, tandem / same region / same contig / other contigs, local amplification (every leaf a copy of one genome in
  one region: written with the note that this pattern is also expected under concerted evolution), conversion flag.
- `dup_locus_ages.tsv`: per locus unit (declared `--locus-pairs`, else regions) the oldest stable node separating its copies with the unresolved
  count beside, locus establishment at the split, local amplification nodes.
- `dup_tests.tsv`: after - before the split per organisation statistic, weighted and unweighted, label permutation across nodes (`--permutations`,
  `--seed`), BH over the run, NEG control (`--neg-datasets` label-shuffled data sets of `--neg-permutations`).

#### 3.6.4 `family imbalance` (port of WL62) [EXPERIMENTAL]

```text
python -B -X utf8 hogweave_cli.py family imbalance --units U.tsv --copies COPIES.tsv --copy-key "{hap}:{gene_id}" --hap-col hap --haplotypes Gar,Mac --group-col group --group-kind-col group_kind --category-col spatial_category --category-kind-col spatial_kind --focal-col largest --group-system orthogroups_only=group_og --only-kind "tree_groups_only=tree group" --source-col source --catalogue RUN/catalogue.tsv --out IMB
```

- Per unit: N (net), G1 (groups inside the focal copies), G2 (groups, complete repertoire), G3 (spatial categories), G4 (group x category);
  copies without a group are never imputed (`*_resolved` leaves them out, the plain value keeps them as one explicit category, a lower bound).
- Two declared variants, written side by side, neither chosen (author decision pending): v10A = the focal scope (`A_*`, G1) on its own
  denominator (`*_norm_own`) and on the unit denominator; v10B = the complete repertoire (`B_*`, G2-G4) on the unit-wide denominator; the group
  column may mix systems, so every `--group-system` and `--only-kind` value stands beside G2. `imbalance_variants.tsv` lists the two.
- Controls (`--controls`, default 99, `--seed`): haplotype labels shuffled among the copies of a unit; median and 95 % range beside G1-G4.
- `imbalance_stratified.tsv`: the measures within each stratum of the annotation source (`--source-col`), of `--stratify-col` columns and of the
  computed / declared confounders (`--catalogue`, `--genome`, `--repeats`, `--genes`, `--confounders`).
- A copy listed twice for one unit, or placed in two cells, is refused. Counts only: no value is a gain or a loss.

#### 3.6.5 `family rank-clusters` (port of L19 gfcrank) [EXPERIMENTAL]

```text
python -B -X utf8 hogweave_cli.py family rank-clusters --catalogue RUN/catalogue.tsv --genes Gar=gar.gff3 --genes Mac=mac.gff3 --delta-r 1,2,3,6,11,21 --min-size 2,3,5 --exclude-intervals mask.bed --null-replicates 20 --known-arrays known.tsv --compare RUN/clusters.tsv --out RANK
```

- Rank universe = every gene-level record of `--genes` (GFF3, or BED with the gene id in the name column), ranked per haplotype and contig
  by (start0, end, id); loci in `--exclude-intervals` are not ranked. A copy whose `--rank-id-col` (default `record_id`) is a ranked locus
  takes its rank; any other copy sits between ranks (counted as a member, never as an intervening gene).
- delta_r = ranked loci strictly between two consecutive members + 1; runs = single linkage at delta_r <= D. Every D of `--delta-r` and
  every minimum of `--min-size` is written side by side; no setting is chosen. Strict (delta_r = 1) and one-spacer (<= 2) arrays are
  descriptors inside the runs; boundary and review flags as in gfcrank.
- `rank_sweep.tsv`: runs per D x minimum, all members and ranked members only, beside the shuffle null (ranked loci shuffled among the
  rank positions of their contig; `--null-replicates`, `--seed`; descriptive, no P value).
- `--known-arrays` (positive_id, copy_id): POS recovery state per setting. `--compare`: membership crosswalk with another cluster call
  (identical / inside_larger_other / other_is_subset / split_over_k / partial_overlap / no_cluster_in_other).
- Members: locus confounders (`--genome`, `--repeats`, `--genes`) and declared ones (`--confounders`); 'in run' raw and stratified per D.
- The gap rule of record (M047, bp gap from the running maximum end) is `family clusters`; it is not repeated here.

#### 3.6.6 `family correspondence` (port of L20 fc05_controls) [EXPERIMENTAL]

```text
python -B -X utf8 hogweave_cli.py family correspondence --clusters RUN/clusters.tsv --haplotypes Gar,Mac --anchors-b B.tsv --anchors-b-symmetric --anchors-c1 C1.tsv --orthogroups OG.tsv --kmer-pairs K.tsv --tol 250000,1000000,2000000 --near 5,10 --dependency-b-c1 partial --shuffles 20 --plants --out CORR
```

- The positional rule M126 (W32 step 03) with every constant as a parameter: composition (A, orthogroup share), collinearity anchors (B),
  whole-genome-alignment projections of non-member genes (C1), declared flank k-mer pairs (C2). Classes: concordant counterpart, syntenic
  counterpart with internal rearrangement, one-to-many, relocated candidate, unresolved (with the reason).
- Anchor tables: `src_hap, src_contig, src_pos, tgt_contig, tgt_pos [, gene_id]` (one direction per row; `--anchors-b-symmetric` uses each
  row both ways). Orthogroups: `copy_id` + `--orthogroup-col`. The two genomes are declared (`--haplotypes A,B`).
- `--tol`, `--near`, `--nearby` (or `off`), `--a-cut` are grids: every setting is written side by side (`correspondence_settings.tsv`),
  none is chosen. `--dependency-b-c1` states how the B and C1 lines depend on each other (default unknown).
- Controls per setting: C017 (`--shuffles`, `--seed`) identities of the B-side clusters shuffled among positions, within contig and
  genome-wide; C016 (`--plants`, `--reloc-distances`) in-silico relocations and identity exchanges of concordant pairs. Verdict per cell
  alone (POS- >= 0.80, NEG- <= 0.05), Wilson intervals; a move inside the tolerance is 'not judged'.
- `correspondence_clusters.tsv`: outcome per cluster with locus confounders; stratified and association tables beside it.

#### 3.6.7 `family locus-pairs` (port of the L22 fc10 data layer) [EXPERIMENTAL]

```text
python -B -X utf8 hogweave_cli.py family locus-pairs --catalogue RUN/catalogue.tsv --haplotypes Gar,Mac --pairs ONE_TO_ONE.tsv --out LP
```

- Regions of each unit per genome and contig (gap rule, `--region-gap`, `--region-min`); for each leading region the window of the other
  genome is taken from the supported one-to-one pairs of its NEIGHBOURS (`--reach`, `--inner`, `--min-neighbours`), reversed when the rank
  correlation of the neighbour positions is negative, widened over regions of the same unit nearby (`--merge-margin`, `--cap-extra`) and
  padded (`--pad-min`, `--pad-frac`). Never from the unit's own copies or from group membership.
- One-to-one table: `a_copy, b_copy, a_contig, a_start0, a_end, b_contig, b_start0, b_end, supported` with a stated coordinate base.
- A region without a window keeps the state 'no corresponding locus found from one-to-one neighbours' (not 'absent'); per unit, found / not
  found and the copies in regions below the minimum are counted. The page is drawn by `plot locusmap` from tables.

#### 3.6.8 Module `comparative`: `cafe-branches` and `miniprot-loci` (port of L78) [EXPERIMENTAL]

A built-in module for the outputs of comparative programs run on a species panel; no program is run.

```text
python -B -X utf8 hogweave_cli.py comparative cafe-branches --run base_t1_17=CAFE/base_t1_17 --run base_t1_12=CAFE/base_t1_12 --branches BRANCHES.tsv --rule-runs base_t1_17,base_t1_12 --rule-branch Clariidae_stem --rescue base_t1_17=base_t1_16 --out CAFE_READ
python -B -X utf8 hogweave_cli.py comparative miniprot-loci --gff Gar=Gar.all.gff --gff Mac=Mac.all.gff --queries QUERIES.tsv --genome-species Gar=Clarias_gariepinus --annotated-genes GENES.tsv --out MP
```

- `cafe-branches`: branches are declared as tip sets (`branch, tip [, role]`; role `NEG...` marks a control branch); the CAFE node is the
  stem of the tips' most recent common ancestor in `<model>_asr.tre`. Per family x branch: change, branch P, BH q over every family of the
  run (families with family P >= alpha enter with P = 1), count at the node. A declared rule over several runs (`--rule-runs`, `--rescue`)
  marks supported expansions / contractions (significant with the same sign in every rule run).
- `miniprot-loci`: the query table names every query (`query, orthogroup, query_species, protein_id [, role]`). Counted hit = coverage >=
  `--min-cov` and identity >= best identity of the query in the genome - `--identity-drop`; loci = overlapping counted hits of one orthogroup
  on one target; intact = a hit with coverage >= `--intact-cov`, no frameshift, no stop; annotated / new from the genome's own species
  (`--genome-species`); genes overlapped from `--annotated-genes`. A locus is a candidate copy; not found is never absent.

#### 3.6.9 `family sign-test` (port of L86) [EXPERIMENTAL]

```text
python -B -X utf8 hogweave_cli.py family sign-test --copies COPIES.tsv --haplotypes Gar,Mac --group-col hog --step-col step --step-order annotated,disrupted,unannotated --cumulative --out SIGN
```

- Shared groups (copies in both genomes), d = A minus B; group-level exact two-sided sign test; the same with groups joined into physical
  loci (`--gap` single linkage in either genome, union-find) and into contig blocks; the locus-level sign flip (exact up to `--exact-max`
  loci, else `--draws` with `--seed`); leave-one-contig-out min-max. All side by side, none chosen; they share the groups (dependent).
- Steps (`--step-col`, `--step-order`, `--cumulative`) reproduce counting rounds such as annotated / + disrupted / + unannotated copies.

#### 3.6.10 `family arch-classes` and `family arch-compare` (port of L21 gfcarch, classes and homologous comparison) [EXPERIMENTAL]

```text
python -B -X utf8 hogweave_cli.py family arch-classes --catalogue RUN/catalogue.tsv --similarity PAIRS.tsv --similarity-source "local SW, BLOSUM62" --identity 0.5,0.7,0.9 --out AC
python -B -X utf8 hogweave_cli.py family arch-compare --clusters RUN/clusters.tsv --catalogue RUN/catalogue.tsv --classes AC/arch_classes.tsv --identity 0.7 --pairs CORR/correspondence_pairs.tsv --pair-filter "class=concordant counterpart" --out AX
```

- `arch-classes`: classes of the copies of each unit (genomes pooled) by complete linkage: every pair of a class passes identity AND
  coverage; every cut-off of the grid side by side; a copy without a protein is its own flagged class; chaining audit (single-linkage
  classes holding a failing pair). The similarity table (`copy_a, copy_b, identity, coverage`, self rows) is made by any local aligner.
- `arch-compare`: signed class paths (class + strand in genomic order) of DECLARED homologous cluster pairs; distance = edit distance /
  longer path, minimised over reversal with sign inversion; split into copy number, class turnover, reordering and orientation; co-optimal
  alignments counted; retained copies, neighbours and relative orientation kept.
- The rest of gfcarch (path features, modules and periodicity, shape model, additions, controls, figures) is the architecture layer of
  ArchWeave (which loads those lane modules); it is not repeated here.

#### 3.6.11 `comparative topo-weights` and `family comembership` (port of WL22, topology weighting and subset-tree co-membership) [EXPERIMENTAL]

```text
python -B -X utf8 hogweave_cli.py comparative topo-weights --trees TREES.tsv --tip-groups TIPS.tsv --groups A,B,C,D --min-support none,0.7,0.9 --reference A,B --positions POS.tsv --regions REGIONS.bed --neg-control --out TW
python -B -X utf8 hogweave_cli.py family comembership --ml-tree ML.treefile --replicates ML.ufboot --leaf-map LEAVES.tsv --species-tree SPECIES.nwk --levels N12,N13 --focus-species SP_A,SP_B --record-support 80,95 --n 200 --controls --out CM
```

- `topo-weights`: for every combination of one tip per declared group (complete enumeration), the unrooted topology of the induced
  subtree; weight = share of combinations. Unresolved combinations (polytomy, branch below the cut-off) kept apart. Tips enter groups by
  the declared table only. Support cut-offs side by side; summary with Wilson and a seeded gene bootstrap; with positions and a BED of
  regions: inside / outside summaries and a permutation test of the reference topology weight. NEG: tips shuffled among groups.
  Own implementation of the definition of Martin & Van Belleghem 2017, not the Twisst program.
  Inside against outside: `P_two_sided` shifts the weights along the genome by every step, so neighbouring trees stay together. `P_if_trees_were_independent` (single trees
  shuffled) is far too small when neighbours are alike; do not use it for a conclusion. "Not significant" from few trees says little.
- `comembership`: per replicate tree, species-overlap reconciliation under every root of the root set; groups at a level must agree under
  every root, else the copy is unresolved_by_root. Long table of the share of assessable replicate trees in which two copies share a group,
  per-copy stability against the ML tree cut by the same rule, recovery of the ML duplication nodes, POS (ML repeated) and NEG (labels
  shuffled) controls. No support threshold on replicate trees; the rule of record on the ML tree (`--record-support`) is reported beside.

#### 3.6.12 `comparative miniprot-subloci` and `comparative anchor-loci` (port of WL55, genome validation of expansions) [EXPERIMENTAL]

```text
python -B -X utf8 hogweave_cli.py comparative miniprot-subloci --gff G1=G1.all.gff --gff G2=G2.all.gff --queries QUERIES.tsv --genome-species G1=Species_one --out SUB
python -B -X utf8 hogweave_cli.py comparative anchor-loci --loci SUB/miniprot_subloci.tsv --anchors ANCHORS.tsv --anchor-gff G1=anchors_G1.gff --window 3000000 --out ANC
```

- `miniprot-subloci`: the counted hits of `miniprot-loci` split to array resolution (hits linked when they overlap by half of the longer
  interval; a group more than twice as long as a group it overlaps is a spanning alignment and is attached, never creating or merging a
  copy). Candidate class per sub-locus (intact / pseudogenic / partial / unresolved; every class counted), one-to-one matching of the
  genome's own records, duplicate-record candidates, records not recovered, verdict against the annotation (agrees / undercount /
  overcount), reconciled counts (primary, intact only). Queries of role posctl / negctl give the control table.
- `anchor-loci`: the locus class of each sub-locus from declared flanking anchor genes (table query, locus_class) searched with miniprot:
  >= 2 anchors of a class on the same sequence within the window; ties ambiguous; none unassigned.

#### 3.6.13 `family dup-modes` (port of WL05 night lane D1, duplication modes) [EXPERIMENTAL]

```text
python -B -X utf8 hogweave_cli.py family dup-modes --genes GENES.tsv --pairs PAIRS.tsv --outgroup OG1=OG1_PAIRS.tsv --outgroup-genes OG1=OG1_GENES.tsv --counterparts CROSSWALK.tsv --split-ds 0.13 --exclude-bed ASSEMBLY_DUPLICATES.bed --out MODES
```

- DupGen_finder-style modes with precedence collinear > tandem > proximal > transposed > dispersed, per pair and per gene (highest
  precedence among its pairs). Collinearity = MCScanX-style dynamic programming over gene order (own implementation, the lane's
  collinear.py). Transposed = one gene collinear with an outgroup, the other not; retro sub-class from introns and CDS length.
- Old / young collinear by the block median dS (`--old-ds`): no whole-genome event is assumed (the lane's '3R' label is not used).
- Age and polarity only when declared (`--split-ds`, `--counterparts` id table); otherwise the columns say 'not assessed'.
- One-factor sweeps (`--sweep`) and a collinearity null (gene positions shuffled; anchor pairs real vs null).
- The pair universe (e.g. DIAMOND top-5 self hits) and dS (e.g. yn00) are made outside and declared; state them with `--sampling`.

#### 3.6.14 `comparative locus-outcomes` (port of WL06 EVOL registry C6, polarised locus outcomes) [EXPERIMENTAL]

```text
python -B -X utf8 hogweave_cli.py comparative locus-outcomes --counts COUNTS.tsv --focal G,M --sister G=A --sister M=F --out OUT
```

- Counts table: locus_id, genome, copies (`not placed` or blank is kept as such, never read as 0; other text, fractions and negative numbers are refused). Species tree assumed: ((M, F), (G, A)).
- Outcome per locus: SIMILAR, <G>_LINEAGE_GAIN / LOSS, <M>_LINEAGE_GAIN / LOSS, BOTH_LINEAGES, BETWEEN_CLADES_UNPOLARISED, UNRESOLVED, with
  the kind (NEW, LOST, EXPANDED, CONTRACTED). Three tolerances side by side (exact, +-1, max(1, 20 % of the larger) primary) and a flag
  whether the outcome is stable over them.
- Copy counting and locus placement in the four genomes are done before (KWeave / CopyWeave, `anchor-loci`); this command applies the rule.

#### 3.6.15 Input rules of the ported commands (after the independent check of 18 Dec 2026)

Coded once in `hogweave_modules/portcommon.py` and used by rank-clusters, correspondence, sign-test, arch-classes, arch-compare, dup-modes, comembership and
the `comparative` commands:

- a key listed twice is refused with its name; a state text (`-`, `ungrouped`, `unassigned`, `not assessed`, `unresolved`, `nan`, blank) is never a unit, group or class;
- a blank or nan is `not assessed`, never 0, 1, single-copy, new or q = 1; an unknown haplotype, species, contig, query, tip or run stops the command and is named;
- an empty table is refused; a row left out is counted in the header and listed in `*_dropped_rows.tsv` (input, key, reason);
- a value outside its scale is refused (identity in percent, support 0-100 against a cut-off of 0-1, negative copies, `--draws 0`).
- a state text is never an id either (copy_id of a catalogue, gene_id, member_id); an infinite number is refused; a file that must hold one tree and holds two is refused;
- two classes of arch-classes are told apart only by a compared pair that fails. Classes without such a pair, and with a pair that was not compared, stand in
  `classes_not_told_apart`; arch-compare gives no distance for a cluster pair that holds both. A row with a blank identity stays not compared under `--absent-pairs no-hit`;
- `--blank-ds saturated` needs a dS column; `block_dS_values` and `block_dS_saturated` say what the old / young call of a gene rests on.

Options that declare the other reading (defaults in brackets):

| command | option | meaning |
|---|---|---|
| rank-clusters | `--skip-contigs-without-genes` (off) | copies on a contig without any gene of the universe are listed as not assessed instead of stopping the run |
| arch-classes | `--absent-pairs no-hit` (`not-compared`) | the search was all against all: an absent pair is below detection (the lane's reading). By default a copy left alone with an uncompared pair has no class |
| dup-modes | `--blank-ds saturated` (`not-assessed`) | a blank dS is a saturated estimate (the lane's reading); the texts `saturated`, `inf`, `>x` are always read so |
| miniprot-loci, miniprot-subloci, anchor-loci | `--allow-undeclared-queries` (off) | hits of queries outside the table are left out, counted and listed |
| cafe-branches | `--family-p-cut` (0.05) | a family enters the correction with its branch P below this family P, else with P = 1; independent of `--alpha` |

Other changes: dup-modes without an outgroup writes `not assessed: dispersed or transposed (no outgroup)`; a gene whose partner is not in the gene table is not
`single-copy`. comembership shares are over the trees that hold the leaves (column `trees`). correspondence writes how many members have no orthogroup. cafe-branches reads
a branch declared with one tip as its terminal branch. The miniprot commands write a row for every genome x orthogroup with `search_state`. arch-compare leaves the
orientation fields `not assessed` when a copy has no strand. topo-weights counts internal branches of length 0 (still read as resolved, as in the lane).
locus-outcomes keeps the lane tolerance (0 against 1 copy is SIMILAR) and writes `presence_absence` and `single_copy_presence_absence` beside it.

#### 3.6.16 `family trees` from a tree folder (core of WL142 MS09) [EXPERIMENTAL]

```text
python -B -X utf8 hogweave_cli.py family trees --catalogue RUN/catalogue.tsv --tree-folder TREES --leaf-map LEAVES.tsv --species-tree SPECIES.nwk --levels N12,N0 --support 80,95 --scratch SCRATCH --out RUN
```

- A second entry beside `--b4-dir`: gene trees `<tree_id>.treefile` (or `<tree_id>/<tree_id>.treefile`), a leaf map (tree_id, leaf_id | tip_id, species, copy_id, optional
  member_id; a panel leaf has a blank copy_id) and the catalogue. No family file and no fixed path. Trees are read, never built.
- Rule: every fewest-duplication root, ties kept; a duplication counts only when every support value reaches its cut; groups at each level over the catalogue copies;
  a copy whose member set changes with the root is `unresolved_by_root`. The stability layers of B4 (other panels, other topologies) are not run.
- `--scratch` is required: one file per finished tree; a rerun takes unchanged trees from it and computes the others. It must lie outside `--out` and the tree folder.
- Outputs: `tree_groups.tsv` (as before; `tree_group` at the first level), `tree_group_levels.tsv` (every level) and `tree_folder_trees.tsv`.
- In the `family run` configuration: `"trees": {"tree_folder", "leaf_map", "species_tree", "levels", "scratch" [, "support", "tree_suffix"]}`.

#### 3.6.17 `family tree-figure`: one gene tree with its duplication and speciation nodes [EXPERIMENTAL]

```text
python -B -X utf8 hogweave_cli.py family tree-figure --tree U01.treefile --leaf-map LEAVES.tsv --species-tree SPECIES.nwk --tree-groups RUN/tree_group_levels.tsv --level N12 --select old_label=FAM1 --before-label "one label" --group-name "Ancestral gene" --out FIG
```

- How a node is called: a duplication leaves copies of the SAME species on two sides of the node; a speciation leaves different species on the two sides. This is read on the
  full tree with the code that makes the groups (`reconcile.Rooted`), not on the drawn copies and not from positions in the genome.
- Roots: the rule of `family trees` (every fewest-duplication root, ties kept) or a declared root (`--root given | midpoint | outgroup:SPECIES`). A node whose event changes with the tied
  root is `not assessed` (diamond). The figure is drawn under the first tied root; `drawn_copies_below_over_roots` shows where another tied root puts other copies below a node.
- Support: the branch above the node against `--support`. It never changes the event; a node below the cuts or without a value is drawn white with a grey edge.
- Selection: `--copies` (ids or a table) or `--select COLUMN=VALUE` on the leaf map; default every copy. A node whose event on the drawn copies differs from the full tree keeps the symbol
  of the full tree, gets an asterisk and is listed in the header, the node table and the caption.
- Leaf map: every leaf with species; optional `species_label` (short name on the page) and `colour` (#RRGGBB). Nothing about an organism or family is in the code.
- `--later auto`: in a dense clade of one species only the first later duplication has a symbol; the page says how many have none. `all` and `first` force one way.
- Copies of one species that stand together can mean later duplication or gene conversion between older copies. The tree alone does not separate them; the page and the caption say so.
- matplotlib is needed for the figure only; `--no-figure` writes the tables and the caption.

#### 3.6.18 `family mobile-state`: is a family a mobile element that was annotated as a gene? [EXPERIMENTAL]

```text
python -B -X utf8 hogweave_cli.py family mobile-state --copies C.tsv --domains D.tsv [--searched S.tsv --repeats HAP=TE.gff3] [--genome HAP=FASTA --hmm PF03372.hmm.gz --hmm PF00078.hmm.gz] --out MOBILE
```

Run it after the clusters are made. Each family gets one state: `mobile`, `conflict`, `probable`, `host`, `not_indicated` or `not_assessable`, with its evidence. **No family and no cluster is removed.**

- **Domains.** Enzymes of mobile elements (built-in Pfam and CDD list, or `--signatures`) against all other domains. Domains that genes and elements share are neutral: endonuclease PF03372,
  RNase H PF00075 / PF13456, PIF1, THAP, LDOC1 / RTL, zinc knuckle, chromodomain. The RNase H of reverse transcriptase (PF17917, PF17919) counts as an enzyme.
  Two copies and half of the copies with a non-neutral domain are needed. One copy with a host domain is enough for `host`; a warning says when it is a minority.
- **`conflict`.** Half or more of the copies with an enzyme also carry a host domain, as in genes that took over an enzyme (CENP-B, telomerase). A gene that consists of the enzyme alone (HARBI1, PGBD5) is still called `mobile`.
- **Names.** Pfam, CDD, SMART, SUPERFAMILY and PROSITE accessions are read, with or without a version. Coils, disorder, PANTHER families and unknown names are counted in the header and not used;
  add your own with `--signatures` (kind `mobile`, `neutral`, `host`). Values of `--databases` that do not occur, and tables without one matching copy, are refused.
- **Repeats.** Share of the gene under named repeats; unnamed ones apart. Never enough for `mobile`: repeat libraries often hold normal gene families. The class beside it (`repeat_class`) is the label of the library as given; it can be wrong and decides no state. The element type comes from the enzymes in the DNA.
- **Element around the gene.** At least two different enzymes on the strand of the gene, in the order of a LINE or LTR element, gaps up to `--max-gap`, and the gene inside.
  One enzyme near a gene is no evidence. Copies within `--place-gap` are one place, because a tandem array repeats its surroundings too; at least `--min-places` places are needed.
  A place counts when half of its copies are inside, and the places are counted in one haplotype: the same locus in two haplotypes is one observation.
  The header says which element types the given models can find. `0 inside` says nothing about a type that they cannot find.
- `MOBILE_CONTROLS.tsv` gives the same shares for genes of `host` families of similar length. When they lie inside elements at half the rate of the family or more, the element rule is not used.
- A table that is not given, or a contig that the repeat annotation does not know, is `not assessed` for that evidence, never 0. `--hmm` needs the package pyhmmer; `--enzymes` takes a table instead.
- `host` does not prove that a gene works. A gene that came from an element long ago and now serves the organism can be called `mobile`: a person decides.

On the 444 clustered families of the catfish genomes: 3 mobile (one on weak evidence, see its warning), 417 host, 12 not indicated, 12 not assessable. In the cfdp2-like family 17 of 26 copies lie inside a LINE; 0 of 100 control genes do.

## 4. Exports

### 4.1 Feature annotations

```text
python -B -X utf8 hogweave_cli.py export annotate --levels <levels_per_copy.tsv> --b4 <B4_end_to_end_FAM.tsv> --domains <domain rows> --family NLR --out <dir>
```

Writes `features.tsv`, `links.tsv`, `crosswalk.tsv`, `feature_annotation.tsv`, `sets/<level>.tsv`, `CHECKS.tsv`, `EXPORT_MANIFEST.tsv`. With `--b4` the tree-group columns follow the rule "unresolved over loss-minimised groups" and the column `interval_source` is filled. `--hog-source HOG7` takes the 7-species HOG as the `hog` column (default HOG17r); `--domain-databases Pfam,SMART` chooses the databases.

Read the output: `tree_group_reading` has six values (`hogweave_modules/rootrule.py`, READINGS): `root_stable_group`, `residual_group`, `unresolved_root_dependent`, `unresolved`, `not_assessed`, `root_set_not_recorded` (the B4 table does not record its root set). The command prints the tally. `--family` names the family feature of every copy (default: the column `family` of the levels table; without both, no family feature is written). Relations of `links.tsv`: `copy_of_gene`, `member_of_family`, `located_in_cluster`, `cluster_of_component`, `member_of_OG`, `member_of_HOG`, `member_of_tree_group`, `member_of_residual_group`, `domain_of_copy`.

### 4.2 Domains on the genome

```text
python -B hogweave_cli.py export map-domains --features <dir>/features.tsv --gff Gar=<Gar.gff3> --gff Mac=<Mac.gff3> --out <dir>/features_domains_mapped.tsv
```

Each domain row gets the CDS blocks of the model transcript of its gene (`attributes.blocks`) and the outer span. A domain whose range ends beyond the CDS keeps its reason in `coordinate_note`. Use it only when the scanned protein is the protein of the model transcript.

### 4.3 Variant set files

```text
python -B hogweave_cli.py export sets --variants <cohort.vcf.gz> --features <features.tsv> --links <links.tsv> --out <dir> [--levels domain,copy,gene,hog,family]
```

`--levels` takes any contract level (`variant, domain, segment, copy, gene, cluster, component, tree_group, hog, copy_slot, orthogroup, family, locus`; default all); only features with an interval (`domain, segment, copy, cluster, locus`) take variants directly, group levels take them through the links. `variant_feature.tsv`: `variant_id, contig, pos1, ref, alt, feature_id, feature_level, via` (pos1 = VCF POS, 1-based); `set_names.tsv`: `set_name, feature_id, feature_level, n_variants`.

Writes `variant_feature.tsv`, `set_names.tsv`, `regenie/<level>.setlist`, `regenie/annotations.tsv`, `regenie/masks.txt`, `saige/<level>.group`, `plink/<level>.set`. One set = one feature; one annotation = one level. Variant names are `<contig>:<pos>:<ref>:<alt>`; give `--variant-name-column` when the genotype file names its variants in another way.

### 4.4 Aggregating per-fish values

```text
python -B hogweave_cli.py export aggregate --values <values.tsv> --links <links.tsv> --out <group_values.tsv> [--stat sum|mean] [--levels gene,cluster,hog,family]
```

`--child-level` names the level of the rows of `--values` (default `copy`; e.g. `segment` for IgH values). A group gets a number only when every member has one for that fish. Otherwise the state is `NOT_ASSESSED`, the reason counts the members per state, and the partial number is in `raw_value`.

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

Use it before any measurement of overlap, gaps or nesting. The command rebuilds the catalogue of each family unit in memory from its input folder (folder of `Gar.lifton.cut.gff3`, `L13_candidates.cut.tsv`, ...; the TRIM and CTL folders are not in this repository) and attaches records only to copies that come back with the same id, contig, interval and strand; every other row gets a state in words and the command ends with exit code 1. copies.tsv is never written. `--engine` names the folder with gfcgraph and `validation/` (default: lane L08 of this repository); `--beside-copies` allows `--out` to be the folder of the copy table (refused otherwise). Output is 0-based half-open; copies.tsv is 1-based closed. `low` / `high` are the smaller and larger coordinate, not 5' and 3'.

### 4.7 Up and down

```text
python -B hogweave_cli.py export members --links <links.tsv> --feature orthogroup:OG0000412 --level copy [--out <dir>]
```

Prints the feature ids below the feature (down the links), one per line; `--level` keeps one level. With `--out` it also writes `<dir>/members.tsv` (`feature_id, member_id, member_level`) and the guard manifest beside it. [TESTED] (planted links of `tests.test_modules`).

## 5. Model transcripts

```text
python -B hogweave_cli.py transcripts model --gff <annotation.gff3> --haplotype Gar --out <dir>
```

`model_transcripts.tsv`: one row per gene (one copy) with the model transcript, the rule step that decided (`decided_by`), CDS and exon lengths, and the transcript another rule would take (`other_rule_transcript`, `rules_agree`). `copy_transcript_crosswalk.tsv`: every transcript of every copy. `decided_by` is one of `single transcript`, `longest CDS`, `longest exon sum`, `smallest transcript id`, `fallback` (no transcript line: exon lines or span of the gene; `model_source` says which). Two rules exist in the repository (this one and the rule of the NLR follow-up scripts); which one is the rule of record is open (author question Q3, section 11.5).

## 6. IgH module

```text
python -B -X utf8 hogweave_cli.py igh build --config config/igh_fclahyb.json --out <dir>
```

About 2 min. `--no-controls` skips the NEG- controls (class-label and order permutations): use it only for a quick look, a result needs them. Reads the germline scan tables named in the configuration; writes the tables of INTERFACE.md, section 7. The command prints the summary numbers, every check with its kind and the NEG- controls, and returns 1 when a check or a control does not pass.

- Expected numbers: `config/igh_ms1_expected.json` (each with its place in manuscript MS1). A changed scan table that no longer gives these numbers makes the run fail on purpose.
- Another complex family or another assembly: copy the configuration, change the paths, the class, `locus_pairs`, `c_roles` and the expected file. Table columns needed: V calls `hap chrom start end strand cls best_ref functionality segment locus rss protein`; C calls `hap chrom start end strand cls gene bits`; J calls `hap region chrom pos strand length best_IMGT_IGHJ`; deletion calls `id s e size n00 n01 n11 D01 nV depth_supported`; genotype matrix `CHROM POS END ID SVLEN <fish>...`.
- D segments are not called. Functional class is sequence-based. One assembly per haplotype.

## 7. Multispecies module

`python -B hogweave_cli.py multispecies build --config lanes/WL68_multispecies_correspondence/code/config/fclahyb_17sp.json --out <dir> --controls --validate`, then `query`, `export`, `annotate-variants`. `build --seed` sets the seed of the controls and window nulls (default 20261208); `--min-free-gb` is its memory gate; `annotate-variants --levels` names the levels written (comma separated). The configuration named here is a project configuration: copy it and change the paths for another project. Manual of the module: `docs/multispecies/MANUAL.md`.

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
python -B -X utf8 hogweave_cli.py plot tiptracks   --leaves B4_figure_leaves_FAM.tsv --nodes B4_figure_nodes_FAM.tsv --tree-id <tree> --architecture architecture.tsv --instances domain_instance.tsv --call-basis <basis> --set SET.tsv --set-label <text> --out BASE [--guard-config weave_guard.json]
```

### Many measurements of many clusters: `clusterlayers` [EXPERIMENTAL]

```
python -B -X utf8 hogweave_cli.py plot clusterlayers --values V.tsv --layers L.tsv --rank POP,CN [--labels N.tsv --group-column theme --at-least CN=6 --top 18 --chosen ID,ID] --out page
```

- `V.tsv`: `unit_id`, one column per layer, optional `<layer>_state` and a group column. An empty value is "not measurable", never 0.
- `L.tsv`: `layer`, `limits` (class limits separated by `|`; a value on a limit belongs to the upper class), optional `code`, `words`, `group`, `type` (`number`, `category` or `ordered` = categories with an order, lowest first), `labels`, `colours`, `decimals`, `in_rows`, `short`.
- `N.tsv`: `unit_id`, optional `label`, `place`, `pin`, `colour`, `note`. For a family without a name use `nameweave family-label`; its note is printed under the table. Without a label the `unit_id` is shown.

Panel A: share of the clusters of each group in each class. Panel B: Spearman correlation of every pair of number or ordered layers (an ordered class counts by its place in the order), over the clusters measured in both
(at least 10), Benjamini-Hochberg over all pairs, and once more without the values whose state is not in `--certain`. Panel C: the highest clusters by `--rank` and the chosen ones, with every value.
The correlations describe; clusters of one family are not independent, and two layers made from the same calls (such as copies that vary and families affected) must correlate.
Panel D, only with `--checks K.tsv` (`code` of a layer, `words`, `confirmed`, `calls`, optional `control` = share that the same look confirms in a control): how many calls a second look confirms. Counts are given, never computed here;
two checks of one kind of call may have different numbers of calls, so the number stands beside each bar.
Written: `_CLASSES.tsv`, `_CORRELATIONS.tsv`, `_CLUSTERS.tsv`, `_CHECKS.tsv`, `_AUDIT.tsv` (shortened or overlapping text). One page holds up to 20 layers, 18 groups and 45 clusters, but not all at once: it is refused above 247 mm.
Class texts that are not given follow the values: `3–4` for whole numbers, `3–<5` when the layer holds fractions. A value whose state says "not measurable", an empty value
whose state says it was measured, and a group called `all` are refused.

### Where the copy differences of families lie: `copydifference` [EXPERIMENTAL]

```
python -B -X utf8 hogweave_cli.py plot copydifference --families F.tsv --a NAME=#COLOUR --b NAME=#COLOUR [--split "COLUMN=words" --compare "COLUMN=words"] --out page
```

- `F.tsv`: `family`, `inside_a`, `inside_b`, `elsewhere_a`, `elsewhere_b` (copies inside matched clusters and elsewhere, in genome a and b), optional `label`, `colour`, `numbered` (yes, or the number to print), and the columns named by `--split` and `--compare`.
- An empty count means "not counted": the family is left out and told in `_AUDIT`, never read as 0. Which clusters are matched is decided before; this command only counts.

Panel A: difference inside against difference elsewhere (a - b); purple = opposite directions. Panel B: the largest summed differences, at most 36 rows; the page says when not all are shown. Numbered families without a difference are plain dots at 0. Panel C, families with copies in both genomes: imbalance
of the totals, |total a - total b| / all copies, against the difference in allocation, |inside a / total a - inside b / total b|. Panel D: copies of the largest numbered families. Panel E (`--split`): imbalance of families without and with
something, Mann-Whitney test. Panel F (`--compare`): imbalance against a number per family, Spearman. Families are not independent draws; the tests describe.
Axes A and B are linear up to 5 copies, then by powers of ten. Points are moved a little apart in A; `_FAMILIES.tsv` holds the true values, `_TESTS.tsv` the tests.

### One locus in two genomes at true scale: `locuspage` [EXPERIMENTAL]

`python -B -X utf8 hogweave_cli.py plot locuspage --spec PAGE.json --out page` (fields of the spec: top of `hogweave_modules/locuspage.py`)

Two tracks on one scale with every copy at its place. Outside each track every copy has a column of its own with its given categories (up to 5 strips) and its group; a fine line leads from gene to column, so crowded copies stay visible.
Labels are the groups with copies on both tracks. Links between the tracks take the colour of the group; links inside one genome are brackets on the outer side. Optional: neighbour genes and their blocks, cluster outlines, marks.
Copies and links are joined by `copy_id` only; groups, links and categories are given. A copy without a link was not linked by the caller: that is not a lost copy. A copy without a strand stands on both sides of the line. A block of neighbours is "turned" when its order, as drawn, runs against the other track; its band crosses. Neighbour pairs at one place of a track have no order and are drawn singly. A pair of copies with two different styles is refused; what lies outside the window is counted in `_AUDIT`. The strips hold one value per copy (two domains in one copy need a value of their own).
Which page when: `locusmap` = any number of tracks and links by coordinates with a registry; `familycard` = all clusters of a family with dosage; `locuspage` = one large locus in two genomes.

Compared with Fig. 4A of MS2B (COMPUTED, 29 Dec 2026): 210 of 210 copies equal in place, strand, group, label, support and motif; 48 of 48 links and their labels; 29 between, 12 and 7 inside. Three blocks of 16, 8 and 23 neighbour pairs, the figure
had 25 in the last {definition: two pairs of the lectin copies themselves were counted as neighbours there}. Changed: one column per copy instead of strips at the gene, where narrow copies hid each other.

### A gene tree with substitutions and cohort variants: `treeprofile` [EXPERIMENTAL]

`python -B -X utf8 hogweave_cli.py plot treeprofile --spec PAGE.json --out page` (fields of the spec: top of `hogweave_modules/treeprofile.py`)

One column per leaf: the tree with its events and support above; below, the share of residues in each window of the alignment that differ from the consensus of the drawn proteins; points = variants of a cohort at or below the score limit.
Tree, root, events, support and scores are given. X is an unknown residue, never a difference. The consensus is the most frequent residue of the drawn proteins, not an ancestor: a large clade pulls it towards itself. A tie goes to the first letter of the alphabet; the number of such columns stands in the key and in `_AUDIT` (with two or three proteins this decides the colours).
A domain has one box per occurrence; pieces inside a box that more proteins have, and domains that cannot be placed, are counted in `_AUDIT`. `other_column_possible` = yes: the residue of a variant could stand in another column just as well, or, when it has no column, could have one. An empty branch length is refused, except at the root.
A leaf without a cohort gets `no_variants` with the reason, and the page says so: no points there is no result. A variant whose residue does not fit the protein, or whose column was trimmed, is counted as not placed.

Compared with Fig. 8A of MS2B (COMPUTED, 29 Dec 2026): 67 of 67 leaves equal in order, share of substitutions, length and domains; 33 of 33 variant counts; 976 of 976 variant columns; 66 of 66 nodes.

### Family locus cards: `familycard`, `cardlibrary`, `cardpatterns`, `cardrecords` [EXPERIMENTAL]

```text
python -B -X utf8 hogweave_cli.py plot familycard   --copies C.tsv [--links L.tsv --domains D.tsv --styles S.tsv --cards K.tsv --families F1,F2] --out BASE
python -B -X utf8 hogweave_cli.py plot cardlibrary  --copies C.tsv [same tables, --features F.tsv] --out DIR [--part 1/2]     then once: ... --index-only
python -B -X utf8 hogweave_cli.py plot cardpatterns --copies C.tsv [--links L.tsv] --out DIR [--min-low 3 --draws 10000 --seed 1]
python -B -X utf8 hogweave_cli.py plot cardrecords  --copies C.tsv --dataset DATASET.json [--links --domains --patterns DIR --cards-dir DIR] --out DIR
```

One card = one gene family of one or more haplotypes or species: copies at their true positions, arrow colour = ancestral group, links between haplotypes
(solid = supported, dashed = not decided, dotted = contradicted by the evidence), relative dosage in a cohort, domains of the longest protein. The tables are described at the top of `familycard.py`; positions are
0-based half-open. **Copies and links are joined by `copy_id` only.** A contradicted link never makes two clusters "matched". A link whose copies do not stand on
one panel is in the links table with `line` = not drawn. `cardlibrary` draws one card per family and a page `index.html` to search, filter and sort.

`cardpatterns` asks per cluster whether copies of one ancestral group, of one strand or with a low call stand beside each other more (or less) than after
shuffling; per cluster pair whether linked copies keep their order; and over all clusters whether low copies more often have no
link, lie at an end, are short, and so on. For the last group the low calls are turned round inside each cluster (circular shift): low copies that stand side by
side may share one event and must not count as independent. A cluster that is too small gives `NOT_ASSESSABLE`, which is not "no pattern". Kept order is partly built in when the
links were chosen with the help of neighbouring genes. The sign of the order follows the direction in which the sequences were written, so a turned order alone
is no inversion.

`cardrecords` writes the cards for a knowledge store or any other reader: `CARDS.jsonl` (one line per family) and `HEADER.json` (assemblies, rules, meaning of
the link grades, md5, what must never be concluded). The dataset file holds what the tables cannot say; an unknown fact goes to `open_points`. Schema
`weave.family_card` 0.2 is a proposal: a change gets a new version. Never read from these files: no link = loss; low dosage = missing copy; dosage = copy number.

Every plot command takes `--min-free-mb` (memory gate, default 1,200) and `--dpi` (figures).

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

(To let the toolkit align the arrays itself and compare single copies, use `archweave.suite arraypage`; `arraypath` draws distances that are given.)

**Array path** (`arraypath.py`, Supplementary Fig. S-R13 A-E; writes `_AUDIT.tsv`: path distance not defined when one species has
no usable element, violins not drawn below 5 copies, values beyond an axis, cells averaged per pixel, density sampling): class path per array (one cell per element; class in both
species teal, one species its colour, no usable sequence grey; a tick for an element without a counterpart), path distance
(total, excess) and paired per-species violins of any per-copy metric (dot median, line IQR, `n=k` below 5 copies). Generic for
tandem gene arrays and tandem repeat arrays. The copy-versus-consensus diagram is in ArchWeave (`archweave.suite copydiagram`).

**Tip tracks** (`tiptracks.py`, [EXPERIMENTAL]): a clade of a stored gene tree with observed tracks at its leaves (tree-group strip, mark of a declared copy set, domain architecture). Inputs: `--leaves` / `--nodes` = the B4 figure tables of the tree (`node_index, parent_index, is_leaf, label_as_given` in the node table; `leaf_id, leaf_label, node_index, species, hap, copy_id` and the group columns in the leaf table); `--architecture` / `--instances` = the ArchWeave domain atlas tables, filtered on `--call-basis`; `--set` = a table whose `--set-column` (default `copy_id`) holds full copy ids; `--share` (default 0.85) = the smallest clade with this share of the set is drawn; `--root-edge parent,child` roots for display only; `--tree-proteins` / `--searched-proteins` HAP=FASTA mark a leaf whose domain search read another protein. Labels come from the identity guard; without it the page is RAW / UNBOUND. Writes `<base>.png/.pdf`, `_LEAF_STATE.tsv`, `_VALUES_SHOWN.tsv`, `_AUDIT.tsv` and the guard files.

**Array path inputs**: `loci` = `locus_id, label, section, n_Gar, n_Mac, n_shared_classes, n_Gar_only_classes, n_Mac_only_classes, path_distance, path_distance_excess` [, `mac_reversed, n_Gar_used, n_Mac_used, mark`]; `paths` = `locus_id, haplotype, path` (class tokens separated by `.`, or one character each; `|` = no usable sequence); `elements` (optional) = `locus_id, haplotype, position` (1-based along the path), `no_counterpart` (yes / no); `copies` = `locus_id, haplotype, <metric columns>`; `--metrics` = a JSON list of panels `{column, title, subtitle, lim, ticks}` (one violin panel per metric column).

Tests: `python -B -X utf8 -m unittest tests.test_plot -v` (39 tests on 18 Dec 2026, under 10 s).

## 8. Adding a module

1. Write a Python module with `add_subparser(subparsers)`; give `NAME`, `VERSION`, `CONTRACT`, `LEVELS_WRITTEN` and the maturity rows.
2. Add one entry to `config/modules.json`: `"<name>": {"path": "<folder, relative to the repository>", "entry": "<module>"}`.
3. Write the files of INTERFACE.md, section 5, with `hogweave_modules.contract.write_tsv` (or `maturity.Writer`, which adds the maturity lines and the manifest).
4. `python -B hogweave_cli.py modules` must show the module as "loaded".

## 9. Tests

```text
python -B -X utf8 -W ignore -m unittest tests.test_modules                 # 43 tests, about 1 min
python -B -X utf8 -W ignore -m unittest tests.test_srcrecords              # 35 tests, about 15 s
python -B -X utf8 -W ignore -m unittest tests.test_tiptracks               # 11 tests, about 15 s
python -B -X utf8 -W ignore -m unittest tests.test_plot                    # 39 tests, under 10 s
python -B -X utf8 -W ignore -m unittest tests.test_family                  # 16 tests, under 10 s (family run, guard route, cluster parity)
python -B tests/run_package_tests.py MODULES WL65 WL58 WL68 L08root        # the suites of this branch, one at a time
```

The classes named REAL read tables of the author's disks and are skipped when those are not found. Counts of 18 Dec 2026 (COMPUTED,
this branch): portable layer 144 tests OK (1 skipped), self-test 37 planted checks pass; L19 35 OK; WL65 41 OK; L08 345 run with
7 failures and 15 errors, all in classes that read the real-data fixtures or lane folders left out of the repository (family cuts,
real layout, inventory rows) {missing runtime dependency}; WL58 4 OK; WL68 (multispecies) 38 OK; L08root 12 OK (`docs/TEST_RESULTS_2026-12-18.tsv`).
Older counts in other documents are of their date (REVIEW.md section 5: 8 Dec; CHANGES.md: the date of each entry).

## 10. Troubleshooting

| what is seen | cause | what to do |
|---|---|---|
| `memory gate: ... waiting` | under 1,200 MB free | wait; the command starts by itself; it stops nothing |
| a module is listed "not loaded" | its folder or entry in `config/modules.json` is not found | correct the entry; the other modules still run |
| `levels_NOT_PRODUCED.txt` | an input of the levels step was not found | the file names it; the base tables are kept |
| IgH check FAIL with "external known answer" | the scan tables differ from those behind MS1 | compare the table dates; do not edit the expected file to make it pass |
| a group has `NOT_ASSESSED` after `aggregate` | a member copy has no value for that fish | read `missing_reason`; the partial number is in `raw_value` |

## 11. Reference (lane WL142, 18 Dec 2026)

### 11.1 Versions

There is one version of HOGweave on a branch: the version of the launcher, `hogweave_modules/__init__.py` VERSION, printed by
`hogweave_cli.py --help` (0.3.0.dev0 on this branch; not released, no tag). The published record is 0.1.1-pre (Zenodo, 3 Dec 2026);
its name stays until a release. The components keep their own version strings, read from the code:

| component | where | version |
|---|---|---|
| launcher and portable layer (`hogweave_modules`) | `hogweave_modules/__init__.py` | 0.3.0.dev0 |
| family run module | `hogweave_modules/family.py` | 0.1.0 |
| gfcgraph (catalogue, graph, B4 tree groups) | `lanes/L08_copy_catalogue_hog_graph/code/gfcgraph/version.py` | 0.7.7 |
| hogweave levels (lane family run) | `lanes/WL65_hogweave_levels_0.2.1/code/hogweave/__init__.py` | 0.2.2 (folder name keeps 0.2.1) |
| hogweave matrices and network | `lanes/L35_HOGweave_cluster_matrices_network/code/hogweave/__init__.py` | 0.1.1 |
| object graph | `lanes/WL58_hogweave_graph_object_layer/code/hogweave_graph/__init__.py` | 0.2.0 |
| output layout (export of record) | `lanes/L93_hogweave_output_layout/code/hogweave_export/__init__.py` | 0.1.1 |
| multispecies module | `lanes/WL68_multispecies_correspondence/code/multispecies/__init__.py` | 0.1.0.dev0 |
| contract written | `hogweave_modules/__init__.py` CONTRACT | weave-contract 0.1.0 (defined in WeaveSuite `weavesuite/contract.py`; local copy `hogweave_modules/contract.py`, compared by a test) |

### 11.2 What runs on a clone alone

The launcher and every `hogweave_modules` command run on a clone with the standard library (plus `psutil` for the memory gate,
`matplotlib` for figures, `parasail` optional): `modules`, `maturity`, `selftest`, `family *`, `export *`, `transcripts model`,
`plot *`, `igh build` (with its scan tables), and the tests of section 9 (REAL classes skip). The lane packages under `lanes/` still
read lane folders by absolute path (`docs/ABSOLUTE_PATHS.md`): the lane family run of section 3.2, the B4 command of section 3.5 and
the multispecies configuration need the author's tables. `aamultik` (sequence network, levels step of 3.2, gfcgraph network) is in
the sister repository KWeave (`lanes/L07_multik_protein_matcher/code`): clone KWeave beside HOGweave and put that folder on
`PYTHONPATH`; there is no install step.

### 11.3 `-X utf8`

On Windows, use `python -B -X utf8` for every command: tables and labels hold non-ASCII signs (the guard signs, `‡`, mm and degree
signs) and a console in another code page stops the print. Elsewhere the flag changes nothing. Commands without it in other documents
are the same command.

### 11.4 Values of state columns (from the code)

| column | values | source |
|---|---|---|
| `membership_state` (B4, catalogue) | `supported`, `candidate`, `rejected` | gfcgraph L08 |
| `copy_class` (B4) | `annotated protein-coding`, `pseudogene record`, `de novo model only`, `unannotated candidate` | gfcgraph L08 |
| `count_eligible` | `yes` (in the universe and membership supported or candidate), `no` | WL65 levels, exports, family catalogue |
| `assignment_state` (B4) | `assigned_root_stable_group`, `in_residual_group`, `unresolved_after_analysis`, `leaf_excluded_from_assignment`, `not_in_tree`, `analysis_not_completed` | `gfcgraph/b4.py` ASSIGNMENT_STATES |
| `assignment_cause` (B4) | empty, `unresolved_by_root`, `gar_mac_level_not_assessable`, `not_grouped_at_this_level`, `unresolved_duplication_inside_group_support_below_rule`, `excluded_copy`, `no_tree_file_delivered_for_the_subset`, `no_requested_level_assessable`, `see_reason_code` | ASSIGNMENT_CAUSES |
| `tree_group_reading` (export annotate) | six values, section 4.1 | `rootrule.py` READINGS |
| `cluster_state` (export annotate) | `cluster`, `single locus (not a cluster)`, a state text of the locus, `not assessed: no locus recorded` | `exports.build` |
| `domain_state` (export annotate) | `<n> domain rows`, `no domain row of the chosen databases (protein in the domain table)`, `not assessed: ...` | `exports.build` |
| `decided_by` (transcripts) | section 5 | `transcripts.decided_by` |
| `state` (family copies_outside_clusters) | `single`, `below minimum`, `excluded: overlaps an excluded interval` | `family.call_clusters` |

**Too few random draws.** `WARNING: too few random draws` in the log or in the header of a table means that no single test of that table could pass, so "nothing significant" does not show that there is
no effect; use the number of draws in the text. `the groups allow only N different arrangements` means that more draws do not help, only larger groups or fewer tests.

### 11.5 Normal order of use, and what stays open

Order for a family: declared unit table -> `family units` -> `family catalogue --round 0` -> `transcripts model` (model transcript; the
catalogue carries it) -> `family levels` -> `family clusters` (with anchors when MS03 delivers them) -> trees outside the tool, B4 ->
`family trees` -> `family export` -> `export sets` / `export aggregate` -> `plot`. `family run` runs the chain from one configuration.
The paths in sections 3.2, 3.5, 6 and 7 name the author's folders and project configurations: copy the configuration and change the
paths for another project.

Open author decisions, not decided here (REVIEW.md section 7): Q3 one model-transcript rule (two rules in the repository); Q4 IgH
(D segments, one model statement, the mirror arrangement, cohort 216 against 226 genotype columns); Q5 the NLR family definition
(a proposal); Q7 per-segment presence per fish for IgH (a new measurement). Change requests not done: CR-ALL-6, CR-88-8, CR-88-4
(INTERFACE.md section 10). Downstream tables were not rebuilt from the rerun under the author's root rule; set files were not read by
REGENIE, SAIGE-GENE, PLINK or GCTA; no independent verifier has tried to defeat the review-branch code or the family run yet.
