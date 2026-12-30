# CHANGES: HOGweave

Each entry = one sync from the WL12 lanes (`tools/sync_from_lanes.py`). File-by-file provenance with sha256: `SYNC_MANIFEST.tsv`.
The code is copied unchanged; nothing in `lanes/` is edited in this repository.

## 2026-12-31, topo-weights: inside / outside test for neighbouring trees (METHOD CHANGE, approved by the author; not released, not pushed)

- `P_two_sided` of `topo_weights_inside_outside.tsv` now comes from shifting the weights along the genome by every possible step. Before, single trees were shuffled, as if neighbours were independent: with nothing planted and
  like trees in stretches of 5 it gave P <= 0.05 in 35 % of 280 sets; the shift gives 1.5 to 4.5 % (120 and 600 trees, stretches of 1, 5 and 20). It finds less: 120 trees in stretches of 5, a share of 0.65 against 0.40 in 5 to 8 %.
  The earlier P stays beside it as `P_if_trees_were_independent`. New column `steps`. The weights, shares and intervals do not change.
- dup-ages: `q_BH` is made from the P values before rounding (they were rounded to 5 decimals first; from 200,000 permutations P could become 0).

## 2026-12-31, warning for too few random draws (not released, not pushed)

- A P value from random draws is never below 1 / (draws + 1), or 2 / (draws + 1) when P is twice the smaller tail. With many tests corrected together, one test alone may then be unable to pass, however strong its effect. The commands below now say so, in the log and in the header of the result table: `plot cardpatterns`, `family correspondence` (C017), `family dup-ages`, `family sign-test`, `comparative topo-weights`.
- A second text tells when the groups are too small: then more draws do not help. No P, q, state, column, default or random number changes. The frozen copies in `lanes/` are untouched. New file `hogweave_modules/drawcheck.py`, the same in every tool of the suite.

## 2026-12-30, equal values no longer decided by the line order (not released, not pushed)

- `miniprot-subloci`: anchor hits with one score: higher identity, then place. `miniprot-loci`: queries with one score: the smaller query id is named; counts are not concerned.
- cluster correspondence: one source position with two targets is ordered by the target.

## 2026-12-28, family locus cards on `feat/wl142-ports2-2026-12-28` (not released, not pushed)

- `family mobile-state` (new; domain and repeat rules ported from the MS2B screen): marks families that are mobile elements annotated as genes, with evidence; removes nothing.
  Independent check (29 Dec 2026): new state `conflict`; domains shared by genes and elements are neutral; rows that are no domain no longer count as a host gene; inputs that do not fit are refused;
  places counted in one haplotype; controls can stop the element rule. On the 444 catfish families two of 419 `host` families became `not_indicated` (their only evidence was a lipoprotein signal).
- `plot clusterlayers`: port of Extended Data Fig. 2 of paper MS2B for any table of clusters and layers. All 1,068 class counts, 136 correlations and 350 shown values of that figure come back.
  Independent check (29 Dec 2026): these numbers confirmed. Corrected for other inputs: class texts and decimals of fractional values, contradicting states, a category called `none`,
  a group called `all`, `$` in names, unknown formats, group names printed as given, unknown `--rename` / `--last-group`.
- `plot copydifference`: port of Fig. 2 of paper MS2B for any table of family counts. All counts, differences and imbalances of 444 families and all 45 printed numbers come back.
  Allocation: 331 of 331 stored values equal; 99 families without a matched cluster now have a value where the stored table was empty {definition}.
- `plot clusterlayers`: layer type `ordered` (classes with an order; they enter the correlations by their place) and panel D with `--checks` (calls confirmed by a second look, with a control). Extended Data Fig. 2 v5 of MS2B comes back:
  1,200 class counts, 153 correlations, 400 shown values.
- `plot locuspage`: port of Fig. 4A of paper MS2B (one large locus in two genomes at true scale); 210 copies and 48 links come back. `plot treeprofile`: port of Fig. 8A (gene tree, substitutions, cohort variants);
  67 leaves, 66 nodes and 976 variant columns come back. Tests: `tests/test_locus_tree_pages.py`.
- `copydifference`, `locuspage`, `treeprofile` corrected after the independent check of 29 Dec 2026 (the numbers of the real pages were confirmed): turned blocks, copies without strand, repeated domains, ties of the consensus,
  numbered families at 0 and everything outside the window are told; empty branch lengths, doubled rows, two styles for one pair, equal colours and text that leaves the page are refused.
- Second check of 29 Dec 2026 (numbers of the real pages confirmed again), then corrected. `treeprofile`: every occurrence of a domain joins the box it overlaps best, a piece inside a box is not a second occurrence, domains that cannot be placed are counted in `_AUDIT`,
  doubled rows and fractions refused, doubt also told for a residue without a column. `locuspage`: the key names a reversed track; neighbour pairs at one place have no order; brackets that look alike are named together; equal signs of two classes and genes of another contig refused.
  `clusterlayers`: a correlation of 0 keeps no sign; percentages rounded from whole numbers, "< 50 %" below a half; a group called `no group` beside empty ones refused. `mobile-state`: wording of `probable`.
- `plot familycard`: port of Extended Data Fig. 8 of paper MS2B; the 18 families of that figure come back copy by copy (191 of 191 copies, 42 of 42 links).
- `plot cardlibrary` (new): one card per family with an index page that works without a network.
- `plot cardpatterns` (new method, not a port): permutation tests of group, strand and low-copy neighbours, kept order, properties of low copies.
- `plot cardrecords` (new): the cards as records (`weave.family_card` 0.2), format agreed with the ROS3 side; a proposal that may change.
- Corrected after the independent check: links have a third state `contradicted` (dotted; never makes clusters "matched", left out of the pattern tests); links
  that cannot be drawn are listed (`line` = not drawn) and links that cannot be used are reported; the one-sided test of low neighbours uses its own tail for
  "not assessable"; the questions across clusters turn the low calls round inside a cluster instead of shuffling single copies; positions and counts must be whole numbers.
- Tests: `tests/test_cards.py` (planted positive and negative cases; class `IndependentCheck` = one test per fault found).

## 2026-12-18, commands ported from lane code on `feat/wl142-ports-2026-12-18` (WL142 MS25; not released, no tag)

- `family tree-figure` (`hogweave_modules/treefigure.py`, new command, not a port): one gene tree with its duplication and speciation nodes and the tree groups as blocks.
  Events are called on the full tree by the grouping code under every tied root, then the selected copies are drawn; nodes whose event differs on the drawn copies, changes
  with the root or lacks support are marked and listed. PNG (300 dpi), PDF, node / copy / block tables, caption draft. matplotlib stays optional (`--no-figure`).
- Second independent check of the ported commands, defects fixed (class `Recheck` and two tests in `TreeFolder`, one test per defect): arch-classes names classes that no compared
  pair tells apart (`classes_not_told_apart`) and arch-compare then gives no distance; a blank row is never a declared no-hit; group ids of `family trees` are checked on the
  ids really used (member_id, else copy_id) and a tree file with two trees is refused; state texts refused as copy_id (every catalogue reader), gene_id and member_id;
  `not_assessed` is a state text; infinite numbers refused; `--blank-ds saturated` refused without a dS column; dup-modes shows how many dS values a block call rests on;
  sign-test counts places with two copy ids; miniprot record columns are not assessed without records; the skip / allow options are named in the headers.
- `family trees --tree-folder` (`hogweave_modules/treefolder.py`): second entry of the tree step from a tree folder, a leaf map and the catalogue, with a required `--scratch`;
  the B4 entry is unchanged. Equal to the stored MS09 groups in 158 of 158 copy x level rows of four units.
- Input rules of the ported commands, coded once in `portcommon.py` after an independent check with 105 planted inputs: duplicate keys refused by name, state texts never a
  unit, group or class, blanks `not assessed`, unknown names stop the run, empty tables refused, left-out rows counted and listed (`*_dropped_rows.tsv`), scales checked.
  New options `--skip-contigs-without-genes`, `--absent-pairs`, `--blank-ds`, `--allow-undeclared-queries`, `--family-p-cut`; new columns in INTERFACE. Valid inputs give the
  same numbers (parity rerun: locus-outcomes 387 of 387, cafe-branches base_t1_17 16,769 of 16,769). Tests: `tests/test_ports_attacks.py`.
- `comparative locus-outcomes` (`hogweave_modules/locusoutcomes.py`): port of the WL06 EVOL v02 outcome rule (polarised locus outcomes from
  copy counts of two focal genomes and their sisters, three tolerances).
- `family dup-modes` (`hogweave_modules/dupmodes.py`): port of WL05 night lane D1 (DupGen_finder-style duplication modes with an MCScanX-style
  collinearity caller, outgroup-polarised transposed copies, sweeps, collinearity null).
- `comparative miniprot-subloci` and `comparative anchor-loci` (`hogweave_modules/subloci.py`): port of WL55 w04 (sub-loci at array resolution,
  candidate classes, record reconciliation, protein controls) and w14 (locus classes from declared anchor genes).
- `comparative topo-weights` and `family comembership` (`hogweave_modules/subsettrees.py`): port of WL22 topology weighting (own exact
  weighting, unresolved apart, regions and NEG control) and of the bootstrap co-membership of root-stable groups (group cutting = L08
  Rooted.hogs rule on the package reconcile; the lane imported gfcgraph from the lane folder).
- `family arch-classes` and `family arch-compare` (`hogweave_modules/archcompare.py`): port of the L21 gfcarch class step (complete linkage
  over a cut-off grid with chaining audit, similarity table as input) and of the homologous-cluster comparison (signed class paths, split of
  the distance). The other gfcarch layers stay with ArchWeave (which loads them from the lane folder); not ported here.
- `family sign-test` (`hogweave_modules/signtest.py`): port of L86 (group-level sign test beside locus-collapsed, contig-block, locus-flip
  and leave-one-contig-out versions; steps declared as a column; scipy / numpy replaced by an exact binomial and stdlib random).
- New built-in module `comparative` (`hogweave_modules/comparative.py`; `family.Step` takes a module name): `cafe-branches` (port of L78
  a03_read_cafe: CAFE5 tables per family x declared branch, BH over every family, declared multi-run rule) and `miniprot-loci` (port of L78
  b03_read_miniprot: counted hits, loci, intact, annotated / new loci). Panel, branches, focus families and thresholds are declared, not coded.
- `family locus-pairs` (`hogweave_modules/locuspairs.py`): port of the L22 fc10 data layer that finds corresponding locus windows of two genomes
  from one-to-one neighbour pairs (constants as options; genomes declared). The fc10 renderers (`render.py`, `ms.py`) are not ported: `plot
  locusmap` (WL121) draws the same page from tables. Labels from gene symbols / descriptions (`_label`) are not ported (name based).
- `family correspondence` (`hogweave_modules/correspondence.py`): port of L20 fc05_controls (rule M126 with its constants as a parameter grid,
  written side by side; C017 shuffled partners and C016 in-silico relocation / exchange on the given evidence; genomes declared, not Gar / Mac;
  dependency class of the B and C1 lines declared). Synthetic fixture generator and the gfcgraph bridge not ported. Parity not run.
- `family rank-clusters` (`hogweave_modules/rankclusters.py`): port of L19 gfcrank 0.1.0 (rank universe, between-ranks members, delta_r runs over a
  grid of D and minimum sizes side by side, strict / one-spacer arrays, boundary and review flags, shuffle null without numpy, POS recovery of
  declared known arrays, membership crosswalk). The lane run script (`run_fc04.py`, project paths and POS cells by label) is not ported. Parity not run.
- `family dup-ages` (`hogweave_modules/dupages.py`, `hogweave_modules/reconcile.py`): port of L28 (speciation-bracketed duplication nodes under a
  root ensemble, root sets side by side, candidate date brackets only from a declared calibration, organisation, locus ages, permutation tests
  with NEG control). Reconciliation moved from L08 gfcgraph.reconcile. Parity: 1,427 / 1,427 lane nodes equal (both root sets).
- `family imbalance` (`hogweave_modules/imbalance.py`): port of WL62 (N, G1-G4 per unit, resolved and explicit, normalised); variants v10A and
  v10B side by side, neither chosen; haplotype-label shuffle controls; strata by annotation source and confounders. Parity: 8,844 / 8,844 lane values.
- Verify fixes of 18 Dec (WL142_TOOLS_ATTACKS, planted inputs turned into `tests/test_family.py::VerifyFixes`):
  `family` catalogue reader refuses a copy id listed twice (names the id); `weaveguard.Page.mark` = RAW / UNBOUND when no object
  was asked (the WeaveSuite rule; `weavesuite/bridge.py` needs the same one-line change, `BRIDGE_MD5` updated); `family.Step.finish`
  rewrites tables and MANIFEST when the guard export changes the mark, so header, MANIFEST and GUARD_MANIFEST agree; `family clusters`
  counts the minimum on distinct intervals (new `--min-counts`, columns `n_distinct_intervals`, `identical_interval_members`);
  table of record: 652 clusters under both rules, 0 changed, 2 clusters hold identical-interval members.
- `hogweave_modules/portcommon.py`: the reviewer-proof defaults of every ported command (scope line, sampling line, locus confounders
  computed from the inputs, declared confounders, counts raw and stratified side by side, unresolved beside resolved, one scheme per run).
- `hogweave_modules/newick.py`: Newick reader with rerooting (moved from the WL52 / L28 lane helpers).
- `family subfamilies` (`hogweave_modules/subfamily.py`): port of WL52 s10 layer 1; subfamily from tree groups, a reference tree or a
  declared column; architecture check by whole tokens. Not ported: member names (NameWeave), CTL keyword groups (declared column).
- `family repertoire` (`hogweave_modules/repertoire.py`): port of WL54 CTL-01; crosswalk of a unit with declared copy sets (copy id or
  exact interval join), placement tiers T1-T8, counts with the ungrouped beside, nesting of the sets. Reasons of absence from states.
- Additive: no file under `lanes/` is changed. Tests: `tests/test_ports.py`.

## 2026-12-17, `plot tiptracks`: resolved labels, guard mark, protein check (WL135 renderer step)

- Tips print the label of the identity guard (`hogweave_modules/weaveguard.py`, byte-identical copy of `weavesuite/bridge.py`; started as a
  separate program). Without a guard, or with an object it does not know, the page carries `RAW / UNBOUND` and publication is blocked.
- `--tree-proteins` / `--searched-proteins`: a leaf whose domain search read another protein than the tree says `different protein in the
  tree`; compared by sequence. Without both inputs the page says that they were not compared (`not checked`).
- New columns `object_key`, object id and states, `protein_check`. Tree, groups and domain intervals are the same as before.

## 2026-12-17, `plot tiptracks` on `feat/weave-seqfeat-2026-12-17` (WL135 increment 2)

- `hogweave_modules/tiptracks.py`: a clade of a stored gene tree with observed tracks at its leaves (tree group, declared set of copies,
  domain architecture read from the ArchWeave domain atlas) and the table of observed leaf states. A species without a domain run
  is `not assessed`. The word PROVISIONAL of an input table is kept on every output. Display root only; nothing is reconstructed.
- Additive: no file under `lanes/` is changed. `tests/test_tiptracks.py`; one row in `docs/MATURITY.tsv` ([EXPERIMENTAL]).

## 2026-12-17, `export source-records`: fix round after the independent check (WL126)

The numbers of the first run were confirmed. Changed:

- Nothing is overwritten. `--out` with one of the six output files in it is refused (before: an existing file could be replaced).
- A unit without rows in the copy table, an empty copy table and missing columns stop or fail the command (before: exit code 0).
- Joining models are compared with the gene models of every rebuilt copy, also the ones copies.tsv leaves out, and with `--annotation` with every other gene. On the stored run 22 models join two or three loci (before 17 {definition: only attached copies were compared}). New column `n_in_copy_table`.
- `rebuilt_not_in_copies.tsv` names the records, the gene ids, the coding bp and the number of candidate records. On the stored run all 207 have none: copies.tsv holds only copies that a candidate record maps to {definition}.
- New checks: units with rows, coding bp against the coding blocks, strand of the gene model against the copy. The engine folder and the scope of the join are in the provenance line. One folder for two units is refused. A copy without a core record is not attached. GFF3 files with a byte order mark are read.

## 2026-12-17, `export source-records` on `feat/source-records-2026-12-17` (WL126)

- `hogweave_modules/srcrecords.py`: the source records of every copy with their original coordinates, and the interval of the gene
  model beside the stored envelope. Cause of the gap {definition}: gfcgraph keeps the records, the B4 tables and copies.tsv do not.
- Additive: copies.tsv and every file under `lanes/` are unchanged. New files: `copy_source_records.tsv`, `copy_intervals.tsv`,
  `models_joining_copies.tsv`, `rebuilt_not_in_copies.tsv`.
- `tests/test_srcrecords.py`: 18 tests. `docs/MATURITY.tsv`: one row added ([EXPERIMENTAL]).

## 2026-12-11, fix round 3 on `feat/locusmap-2026-12-09` (verify/v3 of WL121)

- `_trace` compares haplotypes: the registry gains `a_haplotype` / `b_haplotype` (column or `=literal`); a link that matches its
  source row only with the haplotypes swapped is refused.
- Registry: literal (`=`) values are refused for start / end columns (allowed for haplotype and contig only).
- `source_warnings`: AUDIT `source warning` rows (never a refusal) when a registered source has gene-name / symbol / LOC-like
  column names, LOC-like values, or two id columns equal on a row.
- `tests/test_plot.py`: 39 tests.

## 2026-12-11, fix round 2 on `feat/locusmap-2026-12-09` (allow-list provenance; verify/v2 of WL121)

- Link guard (D2) moved from a word blocklist to PROVENANCE: `evidence_source` must be a run of an evidence registry
  (`load_registry`; spec key `evidence_registry`; CLI `check-links --registry`): file exists, md5 matches, the run declares the
  `evidence_kind`, and the two ends of the link equal the two ends of its source row (`source_row`, 1-based; key-value sources need
  none). Optional `evidence_md5` per row must equal the registered md5. A field without a header is refused.
- The word list is now a secondary, whole-word WARNING only (`WARN_WORDS`, listed in `_AUDIT.tsv` as `link text warning`);
  texts such as 'id 98%', 'product of the AnchorWave alignment' or 'same gene tree group' are no longer refused.
- `plot.planted_evidence` (planted pair table + registry) for the selftest and tests.
- `tests/test_plot.py`: 32 tests (every v2 crafted bypass refused, every v2 false refusal passes, registry and trace checks).

## 2026-12-11, fix round on `feat/locusmap-2026-12-09` (verify-defeat of WL121)

- Link guard (D2): `evidence_source` is required; every text column of a link row is scanned; refused wording now covers ids, gene ids,
  gid, locus tags, accessions, LOC ids, names, symbols, descriptions, products, keywords, 'same gene' and lift-over relations.
- Every link row not drawn is listed in `_AUDIT.tsv` with the end outside the windows (D5); rows with a `panel` value go to that panel only.
- arraypath: path distance "not defined" when one species has no usable element; `_AUDIT.tsv` (D8). Alluvial command: state key and
  `_AUDIT.tsv` (D8).
- `tests/test_plot.py`: 17 tests (every verify bypass refused; audit of undrawn links; panel filter; arraypath audit).

## 2026-12-11, `feat/locusmap-2026-12-09` (lane WL121; proposed hogweave_modules 0.3.0.dev1, not released, no tag; the VERSION constant is unchanged)

- New plotting module `plot` (`hogweave_modules/plot.py`, registered in `plugin.BUILTIN`): subcommands `locusmap`, `check-links`,
  `alluvial`, `arraypath`; maturity rows `plot locusmap / alluvial / arraypath` [EXPERIMENTAL].
- `locusmap.py` 0.1.0.dev0: table-driven locus maps learned from MS2 Supplementary Figs S-R6 (flank cases), S-R5 (duplicated
  segment, gene and identity tracks) and the L90 locus maps (fc10 0.3.1): tracks, reversed tracks, insets, gene classes with a
  minimum width, outlines, zones, SD / gap / edge marks, links as lines or ribbons, strips, label pills, strand runs, value tracks,
  legend from the items drawn, VALUES_SHOWN and AUDIT tables. Link evidence guard: identifier / name / symbol links are refused.
- `alluvial.py` 0.1.0.dev0: the S-R3 alluvial in the house colours (S-R3 and S-R9 drew Gar red / Mac blue).
- `arraypath.py` 0.1.0.dev0: S-R13 panels A-E, generic (element classes + per-copy metrics).
- `figstyle.py`: house style constants and mm helpers (same file as `archweave/figstyle.py`).
- `tests/test_plot.py`: 13 tests (link guard POS+/NEG-, geometry, alluvial counts and tie-averaged Spearman, tokens, planted renders).
- Regression redraws (S-R6, S-R5, S-R3, S-R13) outside the repository: `E:\_WL121_figure_code_into_HOGweave_ArchWeave_2026-12-09\regression\`.

## 2026-12-08, third round on `review-2026-12-08` (fixes of the root-rule verify, REPORT_WL88_rootrule_verify_defeat_2026-12-08.md)

- **gfcgraph 0.7.7: the outgroup root is a sensitivity root of the author's rule**, not a primary root (`b4.ROOT_RULES[...]["outgroup_primary"]`,
  `process_tree(outgroup_primary=...)`; scheme token `every_fewest_duplication_root` without `+outgroup`). The loss-aware rule keeps its outgroup root in the
  primary set (it gives the stored tables back). The 0.7.6 scheme can still be named (`roots=AUTHOR_ROOTS, outgroup_primary=True`).
- `tests/test_root_rule_review.py`: 12 tests; planted cells pinned for all cells of interest (B4-6 below the 0.80 threshold, B4-7, B4-9, LIMIT-1; post-split
  recovery 0 of 20). The planted cells read the species tree from the tracked folder `fixtures/family_nlr/trees/` when the real-data folder is not there (same
  file, same md5): no skip in the repository.
- Record gate (fix 5): `hogweave/universe.py` of the 0.1.1 (L35) and 0.2.2 (WL65) copies: `root_scheme_of_run`, `root_scheme_caution`,
  `record_gate(require_author_scheme=...)`, switch `HOGWEAVE_REQUIRE_AUTHOR_SCHEME` (off until the rerun is taken over); `run_hogweave.py` writes
  `CAUTION_ROOT_SCHEME.txt` for a run folder of another root scheme. Tests in `tests/test_review_fixes.py` (4).
- Maturity: 0.7.7 code [TESTED]; rerun tables of 0.7.7 and 0.7.6 [EXPERIMENTAL]; downstream outputs built from the loss-aware tables [METHOD NOT YET CORRECT].
- `hogweave_modules/rootrule.py` names a 0.7.6 table (`+outgroup`) in `stored_scheme_rule`.
- Rerun T1 of both families under 0.7.7 and a loss-aware control: `E:\_WL88_HOGweave_rootrule_2026-12-08\`; counts in `REVIEW.md` section 0.1.
- After the rerun three COMMENT lines were corrected (two in `gfcgraph/b4.py`, one docstring line of `validation/b4_rebuilt_trees.py`): no code line changed.

## 2026-12-08, follow-up round on `review-2026-12-08` (resolutions of receipt RECEIPT_WL88_WL89_2026-12-08)

- **gfcgraph 0.7.6: the author's root rule is the default of a B4 run** (every fewest-duplication root, ties kept; `b4.CORE_ROOTS = b4.AUTHOR_ROOTS`,
  `b4.ROOT_RULE_DEFAULT`, scheme id token `every_fewest_duplication_root`). The loss-aware roots (`b4.LOSS_AWARE_ROOTS`) are sensitivity only and stay
  selectable (`root_rule("H19_loss_aware_2026-12-01")`, `validation/b4_rebuilt_trees.py --root-rule`). `process_tree` reads the default roots at call time.
  `validation/b4_planted_cells.py` takes `root_rule`. A B4 run folder of 0.7.5 or earlier holds the loss-aware scheme and is not comparable with a 0.7.6 folder.
  Tests: `tests/test_root_rule_review.py` (9 tests); `test_b4`, `test_b4_residual_rootset`, `test_group_provenance`, `test_families` select the earlier scheme
  by name (they pin its outcomes); three version pins raised to 0.7.6.
- Rerun of TRIM16-like and C-type lectin under the author's rule from the existing trees, and a loss-aware control with the same code: outputs on
  `E:\_WL88_HOGweave_rootrule_2026-12-08\` (not in the repository); counts in `REVIEW.md` section 0.1. New tools: `tools/run_b4_on_lane_data.py`,
  `tools/compare_b4_runs.py`.
- `hogweave_modules/rootrule.py`: a B4 table of 0.7.6 is read as stored. `hogweave_modules/reissue.py`: `hogweave export reissue-ids` (plan of the reissue
  of candidate copy ids, old ids as crosswalk aliases; prepared only) and `export annotate --id-aliases`. `tests/test_modules.py`: 43 tests.
- Version labels: `hogweave_graph` 0.2.0 (was "0.2.0.dev0+phaseA (proposed, not assigned)"); levels 0.2.2; portable layer 0.3.0.dev0.
- `tools/sync_from_lanes.py`: rows WL65, WL65s, WL58, WL68; `keep_repo` (files edited or written in this repository are neither overwritten nor removed);
  `include_extra`; a partial sync (`--lane`) replaces the manifest rows of the named lanes. `SYNC_MANIFEST.tsv`: rows of WL65, WL65s, WL58, WL68 added and
  rows of L08 refreshed (rows now: L08 137, WL65 32, WL65s 6, WL58 2, WL68 16). The multispecies module was resynced from its lane (six files changed
  since the first copy; 38 tests).

## 2026-12-08: review branch `review-2026-12-08` (lane WL88; not a sync, not released)

- Copied unchanged: hogweave 0.2.1 of the NLR lane (`lanes/WL65_hogweave_levels_0.2.1/code`: levels, HOG17r / HOG7, seqnet, crosswalks, four kinds of checks,
  follow-up scripts, run helpers of the B4 rebuild with the S02 tree); `hogweave_graph` of WL58 (`lanes/WL58_hogweave_graph_object_layer`); the multispecies
  module of WL68 as delivered on 8 Dec (`lanes/WL68_multispecies_correspondence/code`, `docs/multispecies/`, md5 list of the source in that folder).
- Edited in `lanes/` (the three exceptions to the copy-unchanged rule):
  - `L08 .../gfcgraph/b4.py`: `ROOT_RULES`, `root_rule()`, `root_set_label()`; the root-set text of the tables follows the roots that were run. The default
    (loss-aware roots) and every stored table are unchanged; version string left at 0.7.5 so that run folders stay compatible. Test `tests/test_root_rule_review.py`.
  - `WL65 .../hogweave/hoglayer.py`: `Layer17` uses the focal pair it is given (it read the module constant); input folders by environment variable.
    `hogweave/__init__.py`: version 0.2.2. Test `tests/test_review_fixes.py`. No table of the default run changes.
- New, portable (standard library; no project path in the code): `hogweave_modules/` (contract, plugin, maturity, transcripts, rootrule, exports, sets,
  complexlocus, igh), `hogweave_cli.py`, `config/` (modules.json, igh_fclahyb.json, igh_ms1_expected.json), `tests/test_modules.py` (39 tests),
  `tools/md_to_pdf.py` (from WL68).
- Documents: `REVIEW.md`, `INTERFACE.md`, `SPEC.md`, `MANUAL.md`, `docs/SPEC.pdf`, `docs/MANUAL.pdf`, `docs/INTERFACE.pdf`, `docs/MATURITY.tsv`.
- `tests/run_package_tests.py`: rows MODULES, WL65, WL58, WL68, L08root.
- Not done: `tools/sync_from_lanes.py` and `SYNC_MANIFEST.tsv` do not know the three new lane folders; no lane was resynced.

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
