# Acceptance receipt F-C03: physical-copy catalogue and typed family / HOG graph (lane L08, 2026-11-29)

**Status: IMPLEMENTED_TESTED** (code and fixture tests). **No production run was made; there is no genome result in this lane.**
Every number below comes from a synthetic fixture, or from a 130-kb cut of real files used only to test file layouts.

Lane: `F:\data\_WL_GFC_SD_closure_2026-11-29\L08_copy_catalogue_hog_graph\` (PROMPT.md, INPUTS.md, SOURCES\, code\, RESULTS\). LEDGER row L08 appended. No commit, no edit outside the lane.

## 1. Existing code found: reuse versus new
| Existing | Decision |
|---|---|
| W33 `03_crosswalk.py` (copy x label table R1-R7), M125 units / relations | Not edited. Its outputs are IMPORTED (labels, units, relations, memberships, HOG tables). Copy ids of annotated genes keep the W33 form `Gar:LOC...`; W33 ids of other copies are kept as `prior_ids` aliases. |
| W38 `w38_common.py` loaders (LiftOn, pseudogene, BRAKER3, miniprot) and `recip()`; M131 step 7 union | Rules reused as baselines (reciprocal overlap 0.5; fragment chaining 20 kb / 30 aa). Loaders rewritten without pandas / Biopython and without fixed paths, because W38 is tied to the largest cluster +- 500 kb and has no copy id. |
| L02 V025 crosswalk | Same logic (shared genes, components, shapes) as `og_crosswalk()`, now on copies of the graph. |
| L01 finding (W32 / W33 cluster ids name different loci) | Locus ids are built from coordinates; `crosswalk_clusters()` joins tables by overlap only. |
| No genome-wide copy universe code (G1), no exclusion-BED use in any gene-family script | New: `build_copies()` with a BED argument, flag + ledger. |
No existing script was changed. No method ID was created; the module is not in the methods registry.

## 2. Source files written (all in `code\`)
- `gfc_graph.py` CLI. `gfcgraph\`: `settings.py` (the one settings block), `model.py` (schema, Graph, digest, TSV round trip), `evidence.py` (loaders), `copies.py` (physical-copy merge, exclusion), `layers.py` (labels, orthogroup runs, HOG import, blocks, pair scores), `views.py` (views, loci, matches, components, counts), `invariants.py` (gate), `build.py` (config build, export, queries). About 2,100 lines; Python 3.11 standard library only.
- `config\production_inputs.template.json`: the production paths, never run (`discover` found all 17 paths).
- `fixtures\make_synth_fixture.py` + `fixtures\synth\` (19 files, `EXPECTED.json`); `fixtures\real_layout\` (9 files, 19 kB, cut of real files).
- `tests\test_gfcgraph.py` (59 tests), `tests\stress_synthetic_scale.py` (runtime check on synthetic records).

## 3. CLI and API example
```
cd F:\data\_WL_GFC_SD_closure_2026-11-29\L08_copy_catalogue_hog_graph\code
python -B gfc_graph.py                         # no argument = self-test on the synthetic fixture
python -B gfc_graph.py schema                  # node / edge / view schema + settings
python -B gfc_graph.py discover --out cfg.json # checks the production paths, writes a config, builds nothing
python -B gfc_graph.py build --config fixtures\synth\config.json --out D:\tmp\gfc_fixture
python -B gfc_graph.py check D:\tmp\gfc_fixture
python -B gfc_graph.py query D:\tmp\gfc_fixture --gene Gar:gA2      (also --view NAME, --loci NAME, --counts NAME)
python -B -m unittest discover -s tests -v
```
```python
import gfcgraph as G
g = G.build_file(r"fixtures\synth\config.json"); G.gate(g)            # build + invariant gate
vid = G.build_view(g, G.View("units", "R1_unit"))                      # or locus_source="caller", locus_caller=f
G.count_copies(g, vid)        # {('FUX01','Gar'): 9, ('FUX01','Mac'): 7, ('FUX04','Gar'): 3}
G.copy_record(g, "Gar:gA2")   # evidence, labels, orthogroups per run, HOG lineage, loci per view
G.export(g, out_dir)          # nodes.tsv, edges.tsv, copies.tsv, evidence_ledger.tsv, ledger_*.tsv, view_*.tsv, loci_*.tsv, manifest.json
```

## 4. Fixture and expected result (synthetic; `fixtures\make_synth_fixture.py` documents every case)
24 copies (Gar 17, Mac 7) from 35 evidence records; 2 excluded. Expected and obtained:
| Case | Expected |
|---|---|
| POS- isoforms: 2 LiftOn + 2 BRAKER3 isoforms + 1 miniprot alignment | one copy `Gar:gA1`, class concordant |
| NEG- adjacent paralogues gA2, gA3 under one fused BRAKER3 model | two copies, flag `merge_split_ambiguous`, fused model linked to both as `alternative_model`, no third copy |
| POS- split fragments (protein 1-150, 151-300, 500 bp apart) | one unannotated copy, flag `chained_fragments` |
| NEG- two full-length alignments of one protein | not chained, one per paralogue |
| POS- dispersed member gA4 on another chromosome | kept, own locus of kind `single`, `dispersed = True` |
| POS- copy inside the BED interval (gA8), partial overlap (gA9); NEG- just outside (gA10) | gA8, gA9 flagged excluded, listed in the ledger, absent from all 6 views, kept in the master; gA10 not excluded |
| POS- alias + nested labels (GFCX01 / 02 / 03) | unit view counts 9 Gar copies once (label view: 9, 8, 2) |
| POS- ambiguous orthogroup mapping (gA7 in two orthogroups) | both kept, flag; or one row `ambiguous` under policy `unresolved` |
| NEG- same orthogroup id in two runs (OG0000001 = alpha in one, beta in the other) | crosswalk pairs by shared copies; no id is ever its own best partner |
| POS- HOG import: nested, residual clade, singleton, alternative, no primary, unassigned | 5 imported ids unchanged; lineage `.1 -> .N5.0`; unassigned copies each in their own group |
| POS- context genes inside the alpha cluster | 4 context rows, never counted |
| POS- distinct loci with the same HOG; NEG- HOG-only link | two loci, two components; shared-HOG edges exist but build no component |
| POS- 1:1 component with two evidence types; one-to-many component | two separate `locus_match` edges; shape `n:1` with 3 loci |
Real-layout cut (C_mac_LG01 < 130 kb): 6 copies, 4 concordant, 7 LiftOn isoforms in one copy. This tests parsing only.

## 5. Test output (fixture tests, pasted)
```
python -B -W error -m unittest discover -s tests -v
test_build_check_query ... ok
test_no_argument_runs_the_self_test ... ok
test_NEG_adjacent_paralogues_with_fused_model_stay_two_copies ... ok
test_NEG_antisense_overlap_not_merged ... ok
test_NEG_candidate_row_on_an_annotated_gene_makes_no_second_copy ... ok
test_NEG_fragments_on_minus_strand_in_wrong_protein_order_not_chained ... ok
test_NEG_full_alignments_of_one_protein_are_not_chained ... ok
test_NEG_fused_model_at_exactly_half_overlap ... ok
test_NEG_gene_in_an_intron_is_not_swallowed ... ok
test_NEG_long_alignment_over_two_genes_merges_nothing ... ok
test_NEG_two_genes_of_one_source_never_one_copy ... ok
test_POS_isoforms_and_sources_are_one_copy ... ok
test_POS_partial_alignment_inside_a_gene_is_linked_not_a_copy ... ok
test_POS_single_source_copies_are_retained ... ok
test_POS_split_fragments_are_one_unannotated_copy ... ok
test_fixture_copy_universe ... ok
test_no_evidence_record_is_lost ... ok
test_NEG_copy_just_outside_is_not_excluded ... ok
test_NEG_without_bed_nothing_is_excluded ... ok
test_POS_copies_in_the_bed_interval_are_flagged_and_listed ... ok
test_POS_excluded_copies_are_in_no_view ... ok
test_POS_excluded_copies_stay_in_the_master_with_their_evidence ... ok
test_bed_is_half_open_zero_based ... ok
test_NEG_unknown_member_id_goes_to_the_ledger ... ok
test_POS_alias_and_nested_labels_count_once_per_unit ... ok
test_POS_alternative_and_unresolved_hog_assignments_kept ... ok
test_POS_ambiguous_orthogroup_mapping_is_kept ... ok
test_POS_count_at_a_declared_ancestral_level ... ok
test_POS_imported_hog_ids_nesting_residual_singleton ... ok
test_POS_orthogroup_runs_reconciled_by_membership_NEG_not_by_id ... ok
test_pair_scores_are_separate_typed_edges ... ok
test_NEG_component_without_positional_edge ... ok
test_NEG_copy_in_two_loci_of_one_group ... ok
test_NEG_excluded_copy_in_a_view ... ok
test_NEG_exclusion_flag_removed ... ok
test_NEG_frozen_status_needs_a_freeze_id ... ok
test_NEG_hog_nesting_cycle ... ok
test_NEG_orphan_edge ... ok
test_NEG_rebuild_gate_detects_a_changed_input ... ok
test_NEG_two_genes_forced_into_one_copy ... ok
test_POS_gate_passes_on_the_fixture ... ok
test_POS_ids_stable_across_rebuilds ... ok
test_export_reload_and_byte_identical_reexport ... ok
test_NEG_cluster_tables_are_joined_by_coordinates_not_by_id ... ok
test_NEG_shared_HOG_alone_never_matches_loci ... ok
test_NEG_unregistered_evidence_type_is_refused_and_unplaced_rows_are_listed ... ok
test_POS_callable_absence_differs_from_unresolved ... ok
test_POS_context_genes_recorded_NEG_never_counted ... ok
test_POS_dispersed_member_is_kept_with_its_own_locus ... ok
test_POS_distinct_loci_with_the_same_HOG_stay_distinct ... ok
test_POS_independent_evidence_types_are_separate_edges ... ok
test_POS_one_to_many_component_and_evidence_subsets ... ok
test_POS_two_families_share_one_physical_locus ... ok
test_blocks_are_linked_not_counted ... ok
test_chromosome_wide_rank_includes_non_family_copies ... ok
test_imported_clusters_keep_their_ids_and_leftovers_are_single ... ok
test_loci_of_the_unit_view ... ok
test_locus_caller_plug_and_partition_check ... ok
test_loaders_read_the_real_layouts ... ok
----------------------------------------------------------------------
Ran 59 tests in 3.328s
OK

python -B gfc_graph.py      (output condensed: the 24 invariant lines and 10 expected-value lines are each "ok")
  ok   I01 ... I24 (24 invariants)      ok   rebuild gate: same ids and digest with the inputs reversed (c2401f2ca3976be9)
  ok   expected components / copies_by_hap / copy_classes / digest / edge_counts / excluded_copies / ledger_rows / node_counts / unit_view_counts / unit_view_loci
  ok   export -> reload gives the same digest
copies {'Gar': 17, 'Mac': 7} | excluded ['Gar:gA8', 'Gar:gA9'] | unit view {'FUX01|Gar': 9, 'FUX01|Mac': 7, 'FUX04|Gar': 3}
SELF-TEST PASSED
```
Runtime check on synthetic records (2 x 25,000 genes, 283,332 records): copies 24 s, two views 8 s, gate 6 s, digest 15 s.

## 6. Schema
**Nodes** (id prefix): copy R6 (`<hap>:<gene id>`, or `<hap>:<source>:<chrom>:<start>-<end>:<strand>`), evidence `EV|`, label `LB|` and family_unit `FU|` (R1), orthogroup `OG|<run>|` (R2), hog `HG|<scheme>|` (R3), locus `LC|<view>|<group>|<hap>|<chrom>:<start>-<end>` and physical_locus `PL|` (R4), component `CM|` (R5), block `BL|` (R7).
**Edges**: provenance `evidence_of`, `alt_model_of`; membership `member_of_label`, `label_in_unit`, `label_relation`; orthology `in_orthogroup`, `og_shares_members`; ancestral `in_hog` (primary / alternative / ambiguous), `hog_nested_in`, `hog_in_orthogroup`; physical `in_locus` (role member / context), `locus_in_physical_locus`, `block_in_locus`, `copy_overlaps_block`; correspondence `locus_match` (one edge per positional evidence type), `locus_in_component`; composition `locus_shared_composition` (never builds a component); optional copy pairs `seq_similarity`, `sd_link`, `tree_event`, `copy_correspondence`. Every edge carries metric, value, units, evidence_source, method_version, uncertainty, eligible.
**Copy fields**: hap, chrom, start, end, strand, copy_class (annotated protein-coding / pseudogene record / de novo model only / unannotated candidate), integrity, agreement_class (concordant / transfer_only / de_novo_only / alignment_or_candidate_only), sources, linked_sources, gene_ids, prior_ids, flags, merge_alt_ids, excluded, exclusion_names, exclusion_overlap_frac.
**View** = family level (`R1_unit`, `R1_label`, `R2:<run>`, `R3:<scheme>[@<level>]`) x copy filter x locus rule (`gap_rule` baseline M047, `imported` cluster table, `caller`). View table: one row per (copy, group, locus) with role, R4 locus and kind (cluster / below_minimum / single), dispersed, physical locus, R5 component and state (matched / unresolved / counterpart_absent_callable), chromosome-wide rank.
**Ledgers**: merge (one row per source locus and its decision), exclusion, unresolved_inputs (rows that found no copy), alias_conflicts, og_crosswalk.

## 7. API for the next tasks
- **F-C04 (rank-first clusters)**: `ranked_copies(g, hap, chrom)` and `chrom_ranks(g)` (rank over all non-excluded copies, tie flag); pass the caller as `build_view(g, View(..., locus_source="caller"), locus_caller=f)` where `f(members, group, hap) -> [{"copy_ids": [...], "kind": str, "attrs": {}}]` must place each member exactly once (checked); `gap_rule_caller` stays as the legacy comparison; `crosswalk_clusters(a, b)` for old cluster tables.
- **F-C05 (correspondence)**: `view_loci`, `loci_table`; `add_locus_matches(g, view_id, rows)` (by locus id or by coordinates; evidence type must be registered as positional or composition); `composition_edges(g, view_id, "R3:<scheme>")`; `build_components(g, view_id, component_set, evidence_types)`; `add_locus_absence(g, locus, searched_hap, evidence_source)`; `r5_state`.
- **F-C06 (T = M + U + D + R)**: `view_table(g, view_id, component_set)` gives, per eligible (copy, group): locus kind and `dispersed` (D), `R5_state` matched (M) / counterpart_absent_callable (U) / unresolved (R), copy_class and integrity for count stages, flags `multi_group`, `merge_split_ambiguous`. `count_copies(g, view_id, by=...)`. Raw Gar and Mac counts only; no delta is computed here.
- All: `build_file`, `export`, `Graph.load`, `gate`, `rebuild_gate`, `find_copies`, `copy_record`, `og_crosswalk`, `add_copy_pair_edges` (L07 scores: columns hap_a, id_a, hap_b, id_b, metric, value [, k], renamed through `columns` in the config).

## 8. Known limitations
- Untested on whole real files: only a 130-kb cut was parsed. LiftOn extra-copy ids (`_1`), long miniprot stacks and pseudogene records (exons, no CDS: span overlap) need a first supervised build.
- With the LiftOn-run miniprot files as evidence, every alignment outside an annotated gene becomes an "unannotated candidate" copy genome-wide, family or not (decision 9).
- A long model over two copies is never merged; which reading is counted (one or two copies) is left to the view through `merge_alt_ids`. Fragment chaining joins only consecutive fragments of the same protein.
- Context = copy midpoint inside the locus span; physical locus = span overlap. R5 states come only from what F-C05 supplies; no absence is inferred. The X010 axes (locus-private, repertoire-private, annotation-private) are not implemented beyond `agreement_class`.
- HOG import keeps identifiers and attributes (scheme, level, ancestral node, tree id, root); it reads no tree file. N-level HOG files of the 17-species run are not on disk, so real nesting cannot be imported yet. ML group ids are local to a family tree: imported as one scheme per tree.
- Chromosome names must be unique across haplotypes (the BED has no haplotype column; checked by I10).
- In memory, plain dicts; each view adds its own locus nodes. 40 small files cost about 40 MB on exFAT (1 MB clusters).

## 9. Dependencies
Python 3.11 standard library. No pandas, numpy, networkx, WSL, Galaxy. Inputs only through the config file.

## 10. Open decisions for the author (all in `gfcgraph\settings.py` or the config; none approved)
1. Merge rule: reciprocal overlap 0.5 on CDS (span when a record has no CDS).
2. Fused model versus two models: default keeps two copies with a flag. Which reading is the headline count?
3. Exclusion: any overlap with a BED interval excludes the copy (partial overlaps included).
4. Copy id convention (`Gar:LOC...` for transferred genes; coordinates otherwise; W33 ids kept as aliases).
5. Name of the new class "de novo model only" (BRAKER3 model without a LiftOn gene).
6. R4 rule of record (the open cluster rule); the code ships only the M047 baseline and a plug for F-C04.
7. Names of the positional evidence types (genespace_collinearity, dna_anchor, whole_genome_alignment, flank_kmer_anchor).
8. R3 of record: DendroBLAST N8 groups or the ML tree groups; recover the N-level HOG files or not.
9. Copy universe at the freeze: do alignment-only loci without a family label enter the catalogue, and is W38 v1 (not genome-wide) accepted as a candidate source?
10. 17-species orthogroups: use the W33 gene mapping (`genes_all.tsv`) or the original Orthogroups file with its id map.


---

# Addendum 1 (2026-11-29): evidence-integration interface for WL05 / WL06

**Status: IMPLEMENTED_TESTED (interface only).** No genome-wide import, no new analysis, no production run. Every imported record is PROVISIONAL and carries the digest of the copy catalogue it was attached to. Spec: `SOURCES\WL05_WL06_INTEGRATION_SPEC_2026-11-29.md`.

## A1. Files added or changed (all in `code\`)
- New: `gfcgraph\integrate.py` (about 540 lines), `tests\test_integrate.py` (36 tests), `fixtures\make_synth_evidence.py` + `fixtures\synth_evidence\` (11 tables + `mapping.json`), `fixtures\family_chitinase\` (11 cut files + 3 frozen L11 rows + `config.json` + `mapping.json`).
- Changed: `model.py` (node types `measure`, `dup_node`; edge types `measure_on`, `copy_under_dup_node`), `invariants.py` (9 evidence checks E01-E09 added to the gate; 33 checks in all), `build.py` (config key `evidence_mappings`; exports `evidence_records.tsv`, `duplication_nodes.tsv`), `gfc_graph.py` (commands `attach`, `evidence`), `__init__.py` (version 0.2.0).
- The base fixture, its digest and the 59 earlier tests are unchanged.

## A2. Interface schema
**Evidence record** (node type `measure`, id `MS|<hash>`), one measured value of one source:
dimension (physical_organization / duplication_history / sequence_divergence / population_variation), measure, value, value_type (number / category), units, state (measured / not_estimable), resolution (copy / pair / locus / HOG / aggregate), target_type, targets, source_lane, source_file, source_row, method_label (the source's own label), basis, uncertainty, eligible, conflict_group, conflicts_with, reassigned_from, note, status (PROVISIONAL), catalogue_digest.
**Targets** (edge `measure_on`): copy, pair (two edges), locus, physical_locus, hog, orthogroup, family_unit, label, dup_node.
**Duplication node** (node type `dup_node`, id `DN|<tree id>|<node id>`): tree_id, node_id, position (before_split / within_Gar_lineage / within_Mac_lineage / unresolved / not_applicable), position_as_given, support, basis, source, kept source columns. Created only by `import_dup_nodes()`; optional imported leaves give `copy_under_dup_node` edges.
**Ledger** `evidence_reconcile`: source_lane, file, row, target_type, reason, detail. Reasons: unmatched, ambiguous (id in two haplotypes), one-to-many, id and coordinates disagree, id alone not accepted, membership differs, target in excluded assembly interval, measure / spec refused (rule R1-R4).

## A3. Rules enforced in code
| Rule | Enforcement |
|---|---|
| Physical organisation independent of history | a physical record cannot target a duplication node; a mechanism column is refused in the physical dimension and with basis proximity; a physical import creates no duplication node (E04) |
| No lineage duplication from counts or missing annotation | duplication history needs basis gene_tree / reconciliation / hog_hierarchy (or microsynteny / sequence_copy_validation as complementary); copy_number, annotation_presence, proximity or no basis are refused; duplication nodes need tree id + node id (E05) |
| Divergence stored as measured | measure names or category values that are selection / functional labels are refused (E06); dN/dS is kept as a number |
| Population at the supported resolution | a copy-level record must declare `distinguishable`; if false the record goes to the declared aggregate target with a note and `reassigned_from` (E07) |
| Reconciliation | aliases (gene, transcript, prior ids), coordinates, membership; never a cluster / HOG id alone; excluded targets listed and not attached (E03) |
| Conflicts | records on the same target, dimension and measure that disagree are all kept and share `conflict_group` (E09) |
| Provisional | E08 fails the gate if any record carries the digest of another catalogue |

## A4. Mapping-config example (from `fixtures\family_chitinase\mapping.json`)
```json
{"dup_nodes": [{"file": "WL05_D2b_duplication_events.cut.tsv", "source_lane": "WL05/D2",
   "method_label": "D2b family-tree reconciliation, primary root, run REAL", "basis": "reconciliation",
   "where": {"run": "REAL"}, "tree": "tree", "node": "gene_tree_node", "position": "category",
   "position_map": {"pre_root": "before_split", "Clariidae_stem": "before_split", "Gar_lineage": "within_Gar_lineage",
                    "Mac_lineage": "within_Mac_lineage", "off_path": "not_applicable"}, "support": "SH_aLRT"}],
 "evidence": [
  {"file": "WL05_D1_pairs_modes.cut.tsv", "source_lane": "WL05/D1", "dimension": "sequence_divergence",
   "method_label": "D1 pairwise codon comparison", "row_key": "key",
   "target": {"type": "pair", "hap": "hap", "a": {"id": "a"}, "b": {"id": "b"}},
   "measures": [{"column": "dS", "name": "dS", "units": "substitutions per synonymous site"}]},
  {"file": "WL06_evol_genes_genome.cut.tsv", "source_lane": "WL06/evol_registry_v02", "dimension": "population_variation",
   "target": {"type": "copy", "hap": "hap", "id": "gene"}, "distinguishable": false,
   "aggregate_to": {"type": "locus", "view": "labels"},
   "measures": [{"column": "VAR_SNP_PER_KB", "name": "snp_per_kb", "units": "SNPs per callable kb"}]},
  {"file": "WL06_locus_outcomes.cut.tsv", "source_lane": "WL06/evol_registry_v02", "dimension": "physical_organization",
   "target": {"type": "locus", "view": "labels", "hap": {"const": "Gar"},
              "chrom": {"col": "Gar_window", "regex": "^([^:]+):(\\d+)-(\\d+)", "group": 1},
              "start": {"col": "Gar_window", "regex": "^([^:]+):(\\d+)-(\\d+)", "group": 2},
              "end":   {"col": "Gar_window", "regex": "^([^:]+):(\\d+)-(\\d+)", "group": 3}},
   "measures": [{"column": "OUTCOME", "name": "sister_genome_outcome", "type": "category"}]}]}
```
A field is a column name, `{"const": v}`, or `{"col", "regex", "group", "strip_prefix"}`. Other keys: `where`, `eligible`, `uncertainty`, `resolution`, per measure `na`, `uncertainty_column`, `conflict_tolerance`. `spec_from_inventory(row)` drafts an entry from an inventory row (columns file, worklane, dimension, resolution, hap_column, key_columns, chrom / start / end columns, measure_columns as `name:units:type`, method, basis, distinguishable_column).

## A5. CLI and API
```
python -B gfc_graph.py build  --config fixtures\synth\config.json --out D:\tmp\gfc_fixture
python -B gfc_graph.py attach D:\tmp\gfc_fixture --mapping fixtures\synth_evidence\mapping.json
python -B gfc_graph.py evidence D:\tmp\gfc_fixture                      # counts per dimension, resolution, state
python -B gfc_graph.py evidence D:\tmp\gfc_fixture --target Gar:gA1 --other Gar:gA2
python -B gfc_graph.py evidence D:\tmp\gfc_fixture --view units --level locus
python -B gfc_graph.py evidence D:\tmp\gfc_fixture --summary units population_variation snp_per_kb
```
```python
import gfcgraph as G
g = G.build_file(r"fixtures\synth\config.json")
G.import_mapping(g, r"fixtures\synth_evidence\mapping.json")     # or import_dup_nodes / import_evidence(g, spec, base)
G.evidence_of(g, "Gar:gA1"); G.evidence_of(g, "Gar:gA1", "Gar:gA2")   # copy; pair
G.evidence_view_table(g, view_id, level="copy" | "locus" | "physical_locus" | "group")
G.evidence_counts(g); G.summarize(g, view_id, "population_variation", "snp_per_kb"); G.gate(g)
```
View-table cells are the value(s), `not_estimable` (the source tried and gave none) or `not_measured` (no record). `summarize` has separate columns measured, zero, not_estimable, not_measured, in_conflict.

## A6. Test output (fixture tests, pasted)
```
python -B -W error -m unittest discover -s tests -v      (33 of the 36 new tests listed; the 3 L11 tests of A8 and the 59 earlier ones also pass)
test_NEG_agreement_or_small_numeric_difference_is_no_conflict [TestConflictsAndStatus] ... ok
test_NEG_records_of_another_catalogue_fail_the_gate [TestConflictsAndStatus] ... ok
test_NEG_tampering_is_caught_by_the_gate [TestConflictsAndStatus] ... ok
test_POS_gate_passes_and_import_is_order_independent [TestConflictsAndStatus] ... ok
test_POS_two_sources_that_disagree_are_both_kept [TestConflictsAndStatus] ... ok
test_records_are_provisional_and_tied_to_the_catalogue [TestConflictsAndStatus] ... ok
test_NEG_real_columns_that_the_rules_refuse [TestOneRealFamilyLayout] ... ok
test_real_layouts_are_read_and_every_row_is_placed [TestOneRealFamilyLayout] ... ok
test_what_the_layouts_allow [TestOneRealFamilyLayout] ... ok
test_NEG_every_unplaced_row_is_in_the_ledger_with_its_reason [TestReconciliation] ... ok
test_NEG_targets_in_an_excluded_interval_are_listed_and_not_attached [TestReconciliation] ... ok
test_POS_historical_ids_resolve_through_aliases_and_membership [TestReconciliation] ... ok
test_counts_per_dimension_and_resolution [TestRetrieval] ... ok
test_export_reload_and_cli [TestRetrieval] ... ok
test_inventory_row_becomes_an_import_entry [TestRetrieval] ... ok
test_tables_at_locus_and_group_level_across_views [TestRetrieval] ... ok
test_view_table_keeps_not_measured_apart_from_zero [TestRetrieval] ... ok
test_NEG_unequal_copy_numbers_or_missing_annotation_never_make_a_lineage_duplication [TestRuleDuplicationHistory] ... ok
test_NEG_unknown_position_is_unresolved_and_duplicates_are_listed [TestRuleDuplicationHistory] ... ok
test_POS_duplication_nodes_are_imported_with_their_identifiers [TestRuleDuplicationHistory] ... ok
test_POS_orthogroup_of_the_same_run_checked_by_member_counts [TestRuleDuplicationHistory] ... ok
test_NEG_mechanism_column_is_refused_in_the_physical_dimension [TestRulePhysicalIndependent] ... ok
test_NEG_mechanism_from_proximity_is_refused_as_history_too [TestRulePhysicalIndependent] ... ok
test_NEG_physical_import_creates_or_changes_no_duplication_node [TestRulePhysicalIndependent] ... ok
test_NEG_physical_record_on_a_duplication_node_is_refused [TestRulePhysicalIndependent] ... ok
test_POS_physical_records_attach_to_copies_by_id_and_by_coordinates [TestRulePhysicalIndependent] ... ok
test_NEG_copy_level_population_record_needs_a_declaration [TestRulePopulationResolution] ... ok
test_POS_distinguishable_copies_keep_copy_resolution [TestRulePopulationResolution] ... ok
test_POS_hog_record_placed_through_its_member_genes [TestRulePopulationResolution] ... ok
test_POS_indistinguishable_copy_is_reported_at_the_locus_and_says_so [TestRulePopulationResolution] ... ok
test_NEG_selection_label_is_never_imported [TestRuleSequenceDivergence] ... ok
test_POS_divergence_is_stored_as_measured_on_the_pair [TestRuleSequenceDivergence] ... ok
test_not_estimable_values_are_records_not_zeros [TestRuleSequenceDivergence] ... ok
Ran 95 tests in 5.508s
OK
python -B gfc_graph.py   ->   SELF-TEST PASSED (base fixture digest unchanged)
```
Synthetic evidence fixture: 3 duplication nodes, 29 records (26 measured, 3 not estimable), 18 ledger rows (16 rows or measures refused or unplaced, 2 notes on duplication nodes), 2 conflict groups.

## A7. What the one-family layout test showed
Family: acidic mammalian chitinase-like (GFC096), 7 Gar + 6 Mac LiftOn genes. Cut from WL05 D1 (`D1_genes_modes`, `D1_pairs_modes`), WL05 D2 (`D2b_duplication_events_primary_root`), WL06 (`evol_genes_v02_all`, `evol_genes_v02_genome`, `locus_outcomes_v02`), plus the LiftOn GFF lines and the W33 membership / orthogroup / ML-group rows of the same genes. Layout test only; no number below is a result.
- All rows were placed with no importer written per table: 15 duplication nodes, 290 records (247 measured, 43 not estimable), 0 ledger rows.
- Gene and transcript ids (`gene-LOC...`, `rna-XM_...`) resolve through the aliases. The same LOC and XM ids exist in both haplotypes, so **the haplotype column is required**: without it 11 of 12 rows of `evol_genes_v02_all` are ambiguous.
- The WL06 key column `gene` holds OrthoFinder ids (`Cgari_...`), which are not aliases of the catalogue: 0 rows attach. The column `locus` (LOC id) works. Tables that carry only OrthoFinder ids (WL05 `D2c_Ks_pairs_*`) need a bridge table (field option `derive`, see A8).
- `D2b_duplication_events` gives tree, node, category and support but **no leaves**: the 15 nodes are stored and cannot be tied to copies. `orthogroups_below` is kept as an attribute, not used as a link.
- D1 coordinates are those of the representative transcript; they agree with the gene spans at the 0.5 rule for all 12 genes.
- `locus_outcomes_v02` has its interval inside a text cell (`C_gar_LG22:13237292-13594709 (cluster)`): read with a regex field; it matched one locus of the view.
- Refused by the rules: WL06 `MECH_PRIMARY` (mechanism from position), WL05 `age` and `polarity` of pairs when offered as duplication history with a dS-clock basis. WL06 `POS_CLASS` and WL05 `mode` are stored as physical labels under the source's name.
- `VAR_SNP_PER_KB` / `VAR_HET_PER_KB` have no per-copy uniqueness column in the table. The mapping therefore sets `distinguishable: false` and the records go to the locus (aggregate). This is a proposal.
- Mac LOC128510606 (LG02) is in LiftOn and in no WL05 / WL06 row of the cut: it reads `not_measured`.

## A8. Inventory check
When this lane finished, `F:\data\_WL_GFC_SD_closure_2026-11-29\L11_WL05_WL06_evidence_inventory\RESULTS\` held one file, `IDENTIFIER_CHECK_2026-11-29.tsv` (55 identifier rows; the dataset table with measure columns, resolution and reliability was not there yet). Three of its rows were frozen in `fixtures\family_chitinase\L11_identifier_check.cut.tsv` and run through `spec_from_inventory()` on the one-family cut (class `TestInventoryRowsL11`, 3 tests, pass):
| L11 row | Result |
|---|---|
| LiftOn gene id, `D1_genes_modes.tsv`, column `gene`, haplotype from `hap` | fits as written: 12 of 12 rows placed |
| LiftOn transcript id, `D1_pairs_modes.tsv`, columns `a,b`, haplotype from `hap` | fits as written: 27 of 27 pairs placed. The `id-LOC..._N` form named in the row does not occur in this family and is untested |
| OrthoFinder sequence id, `evol_genes_v02_all.tsv`, column `gene`, haplotype from `sid` | does not fit as written: 0 of 12 placed. It needs a bridge table and the haplotype read from the id prefix. Two field options were added for this (`derive` with a bridge map; `values` to turn `Cgari` / `Cmacr` into Gar / Mac); with them 12 of 12 are placed |
What did not fit: the L11 column names differ from the ones first assumed (`source_file`, `columns`, `haplotype_from`; now accepted); `haplotype_from` mixes column names, constants and "inside the id"; the rows carry no dimension, no measure column, no units and no resolution, so an import entry cannot be completed from this table alone. The bridge used in the test is the `sid` -> `gene` pair of columns of `evol_genes_v02_genome.tsv`, not the ID_MAP file the row names. Rows marked "local id: join by coordinates, never by id" match the rule already coded.

## A9. Limits
- Interface only: nothing was imported genome-wide; real-file behaviour is known for one family cut.
- Records attached to loci belong to a view: rebuilding or dropping the view removes its loci, and the gate then reports the orphaned records (E02). Evidence must be re-attached after the final R4 rule.
- A change of the catalogue makes every record fail E08 by design; there is no automatic re-mapping between catalogue versions.
- Numeric conflicts are flagged only when both sources declare a tolerance; categories conflict whenever they differ, so different vocabularies (D1 `tandem` vs WL06 `TAND`) must be given different measure names or be harmonised by the inventory.
- Orthogroup targets without member genes are accepted only for the same run and with matching member counts per haplotype.
- Duplication nodes hold identifiers and imported attributes only; no tree file is read; no dating, selection, conversion or mechanism analysis exists in the code.
- The LEDGER row L08 was not changed (one row allowed); it does not mention this addendum.

## A10. Open decisions (none approved; `EVIDENCE_SETTINGS` in `integrate.py` or the mapping)
1. Position map of WL05 D2 categories: `Gar_clade_stem` / `Mac_clade_stem` are not mapped (they would be stored as unresolved); `off_path` is mapped to a fifth value `not_applicable` (node outside the Gar and Mac lineages), added to the four values of the brief.
2. Complementary history bases accepted besides the phylogenetic ones (microsynteny, sequence_copy_validation); is a dS clock ever accepted as history?
3. Which column declares that a copy is distinguishable for SNP and CNV records (`CNV_RESOLVABLE`, a mappability table of WL05 V2b, or unique k-mers), and the aggregate target (locus, HOG or family unit).
4. Patterns that mark a mechanism (`mech`) or an interpretation (`selection`, `neofunction`, `subfunction`, `functional diverg`, `adaptive`).
5. Conflict tolerances per measure, and whether WL05 and WL06 labels are harmonised before import.
6. Whether an orthogroup id of the same run with matching member counts is enough, or member genes are always required.


---

# Addendum 2 (2026-11-29): tree import. Synthetic part done; the two family tests WAIT for L12 / L13

**Status: IMPLEMENTED_TESTED for the tree reader and its links, on a synthetic tree only. TRIM16-like and C-type lectin: NOT DONE (points 3-5 of the request), by the author's change of order.** When this part finished, neither `L12_tree_inputs_inventory\RESULTS\` nor `L13_orthogroup_HOG_inputs_inventory\RESULTS\` existed. No tree or orthogroup file was chosen for the two families, and `fixtures\family_trim16\` and `fixtures\family_ctl\` were not cut. No production run, no commit, nothing outside the lane touched. L06 was read, not run.

## B1. Files added or changed (all in `code\`)
- New: `gfcgraph\trees.py` (about 300 lines), `tests\test_trees.py` (24 tests), `fixtures\make_synth_tree.py` + `fixtures\synth_tree\` (`tree.nwk`, `tree_reordered.nwk`, `bridge.tsv`, `ml_groups.tsv`, `ml_group_meta.tsv`, `roots.tsv`, `mapping.json`).
- Changed: `model.py` (node types `tree`, `tree_node`; edge types `tree_edge`, `leaf_is_copy`, `hog_at_tree_node`, `dup_node_at_tree_node`), `invariants.py` (checks T01-T06; 39 checks in all), `integrate.py` (`import_mapping` accepts `trees`, `dup_node_links`, `scheme_tree_checks`), `build.py` (exports `tree_<id>.tsv`), `__init__.py` (version 0.3.0).
- Base fixture digest and the 95 earlier tests unchanged.

## B2. Schema additions
- **tree** (`TR|<tree id>`): source_file, md5, source_lane, method_label, n_leaves, n_internal, top_node_children, serialisation (unrooted when the top node of the file has 3 or more children), rooting_as_given (the source's words), alternative_roots (list of the source's rows, kept verbatim), chosen_root (always empty; T04 fails the gate otherwise), support_labels, status PROVISIONAL, catalogue_digest.
- **tree_node** (`TN|<tree id>|n<index>`): index, is_leaf, label_as_given, support (list as given, e.g. SH-aLRT / UFBoot), support_1, support_2, length, split_id; leaves also species, leaf_id, og, hap.
  - index = position in the order "top node first, then the last child first". It is stable under re-reading of the same file and equals the `gene_tree_node` number of WL05 D2 (`d2_common.iter_nodes`), read from that code.
  - split_id = hash of the leaf bipartition; it does not change when children are written in another order.
- **Edges**: `tree_edge` (child to parent as serialised, marked "not a root"), `leaf_is_copy` (leaf to copy; `eligible = False` on an excluded copy), `hog_at_tree_node` (group is one side of this branch; attribute `away_from`), `dup_node_at_tree_node`, and `copy_under_dup_node` now also made through tree leaves.
- **Ledger** `tree_import`: unmapped leaf, duplicated leaf label, leaf on an excluded copy, several leaves on one copy (note), group not one side of any branch, duplication node not linked and why.

## B3. What the functions do, and what they never do
| Function | Does | Never does |
|---|---|---|
| `import_tree(g, spec, base)` | reads Newick with one or two support values; maps leaves of the catalogue haplotypes to copies through a bridge table and the alias reconciliation; keeps other species' leaves unmapped | reroot, prune, resolve polytomies |
| `scheme_tree_agreement(g, scheme, tree, anchor)` | per group: copies, copies that are tree leaves, whether the group is one side of a branch, the branch and its support | change membership; a group that is not one side of a branch is reported and left as imported |
| `nesting_vs_tree(g, tree, add_from_tree)` | checks every imported nesting against the tree; can add nesting between two IMPORTED schemes where one branch side lies inside the other | create a group, cut a clade, infer a HOG |
| `link_dup_nodes_to_tree(g, spec)` | finds a WL05 D2 node by its number in the same tree file; takes the side "below" only when the source's leaf counts per haplotype fit exactly one side; then links the copies | link when the mapping does not state the same tree file ("another tree: not linked"); guess a side; use a root |

Mapping example (`fixtures\synth_tree\mapping.json`, plus a link entry):
```json
{"trees": [{"tree_id": "T_fix", "file": "tree.nwk", "source_lane": "FIX-tree", "method_label": "fixture ML tree",
   "support_labels": ["SH-aLRT", "UFBoot"], "leaf": {"sep": "|", "species": 0, "id": 1, "og": 2},
   "hap_of_species": {"Fix_gar": "Gar", "Fix_mac": "Mac"}, "bridge": {"file": "bridge.tsv", "from": "leaf_id", "to": "gene"},
   "rooting_as_given": "unrooted ML tree",
   "alternative_roots": {"file": "roots.tsv", "where": {"tree": "T_fix"}, "keep": ["root_rule", "n_tied_roots", "root_note"]}}],
 "dup_node_links": [{"dup_tree": "T_fix", "tree": "T_fix", "same_file": true,
   "expect": {"Gar": "Gar_genes_below", "Mac": "Mac_genes_below"}, "drop_species": []}],
 "scheme_tree_checks": [{"scheme": "MLFIX", "tree": "T_fix", "anchor": true}]}
```
CLI: `python -B gfc_graph.py attach <export dir> --mapping fixtures\synth_tree\mapping.json`. API: `G.import_tree`, `G.TreeView(g, tree).branch_for(copies)`, `G.scheme_tree_agreement`, `G.nesting_vs_tree`, `G.link_dup_nodes_to_tree`, `G.tree_table`.

## B4. Synthetic fixture and expected result
One unrooted tree, 21 leaves, two support values per branch, attached to the synthetic graph.
| Case | Expected and obtained |
|---|---|
| 19 leaves of the two haplotypes | 15 mapped to exactly one copy; the 4 others in the ledger |
| NEG- leaf id not in the bridge; bridge names an unknown gene | listed as unmapped |
| NEG- the same leaf label twice | both listed, neither mapped |
| POS- leaf on the copy in the excluded interval (gA8) | mapped, `eligible = False`, listed; not used in any comparison |
| two leaves on one copy (gA10) | both kept, noted |
| leaves of another species | kept as leaves, not mapped, not in the ledger |
| POS- alternative roots | 2 source rows kept as attributes; `chosen_root` empty |
| POS- groups M.a, M.b | each one side of a branch (anchored, with the branch support) |
| NEG- group M.c (one member sits elsewhere in the tree) | reported "not one side of any branch"; not anchored; membership unchanged |
| POS- nesting stated by the source (M.a, M.b in M.ab) | agrees with the tree; NEG- M.c in M.x reported as not agreeing and kept |
| POS- nesting between two imported schemes from the tree | F.1 nested in C.1; F.2 (not a branch side) gets none; no group created |
| POS- duplication nodes 32 and 27 | linked to 4 and 3 copies through the leaves |
| NEG- node "root", node 999, node with leaf counts that fit no side, node of another tree, mapping without `same_file`, no leaf counts | each listed; no copy linked |
| the tree changes no copy, view or count | catalogue digest and `count_copies` identical with and without the tree |

## B5. Test output (fixture tests, pasted)
```
python -B -W error -m unittest tests.test_trees -v
test_NEG_another_tree_is_said_and_not_linked [TestDupNodeLinks] ... ok
test_NEG_cases_are_listed_and_give_no_copy_link [TestDupNodeLinks] ... ok
test_NEG_without_leaf_counts_the_side_is_not_guessed [TestDupNodeLinks] ... ok
test_POS_duplication_nodes_reach_their_copies_through_the_tree_leaves [TestDupNodeLinks] ... ok
test_NEG_tree_of_another_catalogue_and_tampering_fail_the_gate [TestGateAndExport] ... ok
test_POS_gate_passes_and_import_is_deterministic [TestGateAndExport] ... ok
test_export_reload_and_cli_attach [TestGateAndExport] ... ok
test_tree_does_not_change_copies_views_or_counts [TestGateAndExport] ... ok
test_NEG_duplicated_leaf_label_is_not_mapped [TestLeafMapping] ... ok
test_NEG_unmapped_leaves_are_listed [TestLeafMapping] ... ok
test_POS_every_catalogue_leaf_maps_to_one_copy_or_is_in_the_ledger [TestLeafMapping] ... ok
test_POS_leaf_in_an_excluded_interval_is_kept_and_flagged [TestLeafMapping] ... ok
test_two_leaves_of_one_copy_are_kept_and_noted_and_other_species_are_not_listed [TestLeafMapping] ... ok
test_POS_node_ids_are_stable_under_re_reading [TestNewickReader] ... ok
test_POS_split_ids_do_not_depend_on_the_order_of_children [TestNewickReader] ... ok
test_POS_tree_is_read_with_both_support_values [TestNewickReader] ... ok
test_label_forms_and_NEG_broken_file [TestNewickReader] ... ok
test_NEG_choosing_a_root_fails_the_gate [TestRooting] ... ok
test_POS_alternative_roots_are_kept_as_attributes_and_none_is_chosen [TestRooting] ... ok
test_NEG_group_that_is_not_monophyletic_is_reported_and_not_forced [TestSchemesOnTree] ... ok
test_POS_copies_of_one_group_are_under_one_tree_node [TestSchemesOnTree] ... ok
test_POS_nesting_between_two_imported_schemes_from_the_tree [TestSchemesOnTree] ... ok
test_POS_nesting_given_by_the_source_agrees_with_the_tree_NEG_or_is_reported [TestSchemesOnTree] ... ok
test_copies_outside_the_tree_and_excluded_copies_are_counted_apart [TestSchemesOnTree] ... ok
Ran 24 tests in 8.224s
OK
python -B -W error -m unittest discover -s tests   ->   Ran 119 tests ... OK      (59 + 36 + 24)
python -B gfc_graph.py                             ->   SELF-TEST PASSED (base fixture digest unchanged)
```
The whole suite took 41 s and 106 s on two runs (the machine was busy); the tree tests alone take 8 s.

## B6. Not done, and what it waits for
| Point of the request | State |
|---|---|
| 3. Methodology statement per scheme on disk | waits for L13 (`HOG_METHODOLOGY`, `ORTHOGROUP_HOG_INPUTS`). Not written from my own reading. |
| 4. Fixtures `family_trim16`, `family_ctl`, gate, family tests, counts per haplotype per scheme | waits for L12 (`WHICH_TREE_TO_USE`, `LEAF_RESOLUTION`) and L13 (`TRIM16_CTL_GROUPS`, `ID_MAPPING_CHECK`). Nothing cut. |
| 5. What did not work on the two families (merge / split ambiguities, unannotated and de novo-only copies) | follows point 4. |

Observations made before the change of order, from files read only for their layout (L06 `INPUTS.md`, the first bytes of the tree files it names, WL05 D2 code). They are for L12 / L13 to confirm, not selections:
- Leaf labels of the family trees are `Species|<OrthoFinder id>|<orthogroup>` (e.g. `Clarias_gariepinus|Cgari_...|OG...`). The leaves need a bridge from the OrthoFinder id to the gene id; `import_tree` takes one (`bridge`).
- WL05 D2b numbers its nodes by traversal order of the build-2 `.treefile`, after pruning four projected species in run REAL. The reader reproduces that numbering and has `drop_species` for the leaf counts. This is untested on a real tree.
- L06 `INPUTS.md` states that the W33 ML groups (`hog_n8_ml_sh80_c0.5_genes.tsv`) were cut from the build-1 trees, while WL05 D2b used the build-2 trees. If L12 confirms it, groups and D2 nodes belong to different trees: both can be imported, and D2 nodes would be linked only through the build-2 tree.
- The D2b "root" event has no node number and cannot be linked.

## B7. Limits
- Tested on one synthetic tree of 21 leaves; no real tree has been imported.
- "One side of a branch" is tested on the mapped, non-excluded copies of the two haplotypes only; leaves of other species are ignored in the comparison.
- The side below a D2 node is fixed by leaf counts per haplotype; with equal counts on two sides the node is linked without copies.
- A tree is tied to the catalogue digest (T05): after a catalogue change it must be imported again.
- No tree is drawn; no Fig. 3C glyph table is produced here.

## B8. Open decisions (none approved)
1. Which tree per family is of record (build 1, build 2, or both imported side by side): L12 and the author.
2. Bridge table of record from OrthoFinder ids to gene ids.
3. Whether a group that is not one side of a branch in the tree of record keeps its imported label in R3 views (current behaviour: yes, with the report).
4. Whether leaves on excluded copies stay in the graph flagged (current) or are left out.
5. For a copy with several leaves in one tree: keep all (current) or name one.


---

# Addendum 3 (2026-11-29): reconciliation and HOG extraction as code (corrected contract). Part A done; part B waits for the inventories

**Status: part A IMPLEMENTED_TESTED on synthetic trees with a planted history, and checked against the existing WL05 D2b code on a synthetic tree. Part B (TRIM family and C-type lectin, real validation) NOT DONE: the L12 and L13 inventories were incomplete when part A finished.** No tree was built, no alignment, no OrthoFinder run, no production run, no commit, nothing written outside the lane. No real family file was read for part A.

**Author decision recorded (2026-11-29, frozen):** the reconciled ML gene tree, with HOGs cut at an explicit ancestral species-tree node, is the primary R3 scheme and the default phylogenetic-group axis of every view. It is in `settings.py` (`r3_scheme_of_record = ml_reconciled, decided 2026-11-29`). OrthoFinder N-level HOGs stay the independent comparison, DendroBLAST N8 groups the historical one; incompatible partitions are never merged; the scheme name is written in every table.

## C1. Existing duplication / speciation methods recovered (read, not run)
| | Array-catalogue scripts `21_reconcile_family_trees.py` + `25_hog_n8_ml.py` (source of the W33 ML groups "sh80 c0.5") | WL05 D2 `d2_common.py` + `d2b_genetree_reconcile.py` |
|---|---|---|
| Trees | build 1 (`gene_trees_loci_2026-10-30\families\<slug>\<slug>.treefile`, SH-aLRT only) | build 2 (`family_trees_rerun\families\...\.treefile`, SH-aLRT / UFBoot) |
| Species tree | 17-species ASTRAL tree, backbone collapsed; nodes N0-N15; N12 = Gar / Mac divergence | hand-written topologies MAIN13 (run REAL, four projected proteomes pruned) and SENS17 (run ALL), named nodes |
| Rooting | edge with the fewest duplications; ties counted, **first kept** for the count; duplications collected over ALL tied roots with RootConsistency = share of tied roots | every edge tried; all fewest-duplication roots kept; primary = fewest LCA-mapping losses, then first |
| Node call | species overlap between two child subtrees | species overlap |
| Mapping | smallest named species-tree node holding all species below | LCA of the species set |
| Support | duplication kept only with SH-aLRT >= 80 on the branch above | none in the call; a sweep 0 / 70 / 80 / 90 afterwards |
| Cut into groups | script 25: duplications at N12 or N0, support >= 0.8, RootConsistency >= 0.5; each gene takes the smallest daughter set that holds it, else `<slug>.root` | none (events and counts only) |
| Node numbering | `n1, n2...` in dictionary order of the run (not a tree node id) | index of the node in the traversal of the file (stable) |

Defects or limits found in the existing code (none carried over silently):
1. Script 25 numbers groups by the position in `sorted(set(...), key=len)`: sets of equal size have no fixed order, so `<slug>.<i>` ids are not reproducible between runs.
2. Script 25 groups mix duplications called under different tied roots (RootConsistency >= 0.5): the daughter sets need not be nested, so the result is not the partition of any single rooted tree.
3. Script 25 has no residual / unresolved state: a gene outside every daughter set goes to `.root`, and members that are not tree tips get no row.
4. Script 21 names duplication nodes by a counter, so its events cannot be found again in the tree.
5. The W33 groups come from build-1 trees and WL05 D2b from build-2 trees: two different trees per family.
6. Both scripts hard-code paths and run on import; neither can be called as a library.

**Decision: a minimal adapter, not a reuse by import and not a new algorithm.** `gfcgraph\reconcile.py` implements the same rules (species overlap, LCA mapping, fewest-duplication roots with all ties kept and the D2b loss order, support on the branch above) as callable functions, and adds what was missing: an explicit root input, the unresolved call, a cut defined on ONE rooted reading at a named species-tree node, nesting, residual and singleton kinds, reproducible ids. The test `TestAgainstExistingWL05Code` imports the WL05 D2b module read-only and shows that on the synthetic tree the adapter gives the same node numbers, the same tied roots, the same fewest-duplication score, the same primary root, the same loss count and the same duplication nodes with the same species-tree node. Equivalence on real trees is part B.
Phylogenetics packages: Biopython 1.85 is installed (L06 inventory); ete3, dendropy and others are not. The module uses the standard library only.

## C2. Requirements-to-code mapping (author clarification, section 3)
| # | Requirement | Module / function | Tests | State |
|---|---|---|---|---|
| 1 | Combined genome-wide physical-copy repertoire, distal and dispersed included | `copies.build_copies`, `evidence.load_gff_models / load_miniprot_gff / load_candidates_tsv`, exclusion BED | `TestCopyMerge` (17), `TestExclusion` (6), dispersed-member tests | done; GENESPACE ranks, domain / HMM hits and six-frame routes enter only through candidate tables (no own loader) |
| 2 | Retrieve or construct the family alignment and ML tree | retrieve: `trees.import_tree` (Newick, two support values, leaf bridge) | `TestNewickReader`, `TestLeafMapping` | retrieval done; **construction not implemented** (no tree or alignment building in this step) |
| 3 | Map leaves to copies; reconcile duplication / speciation against the species tree | `trees.import_tree` (alias reconciliation, ledger); `reconcile.SpeciesTree`, `GeneTree`, `roots`, `Rooted` (rules `species_overlap` and `lca`, support-aware) | `test_POS_calls_and_mapping_of_the_planted_history`, `test_NEG_duplication_with_low_support...`, `test_NEG_gene_tree_discordant...`, `test_NEG_polytomy...`, `TestAgainstExistingWL05Code` | done on synthetic trees |
| 4 | Hierarchical groups at chosen ancestral nodes: nesting, residual, singletons, unresolved | `Rooted.hogs(X)`, `reconcile.assign_hogs(levels=[deep ... shallow])`, `scheme_partition(level=)` | `test_POS_groups_at_the_split_node...`, `test_POS_nested_membership...`, `test_POS_nested_scheme_levels_and_lift`, `test_NEG_copies_not_in_the_tree_stay_unresolved` | done on synthetic trees |
| 5 | Compare with OrthoFinder HOGs and alternative ML trees at equivalent resolution, on shared members | `compare_partitions`, `compare_schemes(level_a, level_b, scope)`; N-level tables via `read_orthogroups_wide` + `add_hogs`; `trees.scheme_tree_agreement` | `TestComparison`, `test_NEG_conflicting_scheme_is_reported_and_never_merged`, `TestOrthoFinderNLevelLayout` | done; no real N-level file imported yet |
| 6 | Microsynteny, multi-k, physical organisation as separate layers | edge types `locus_match`, `locus_shared_composition`, `seq_similarity`, `measure_on`; `views.annotation_axes` | `test_POS_independent_evidence_types_are_separate_edges`, `test_pair_scores_are_separate_typed_edges`, `test_POS_annotation_axes_are_independent_columns` | representation done; the microsynteny figure-data table is part B |
| 7 | Record conflicts; sensitivity to rooting, topology, missing copies | `root_sensitivity`, `sensitivity`, `GeneTree(drop_leaves=)`, `compare_schemes` between trees, ledgers | `test_NEG_wrong_root...`, `test_root_sensitivity...`, `test_missing_copies...` | done on synthetic trees |

Coordinator points A4 (views): `views.view_presets` (conservative / inclusive, PROPOSALS), `View.integrity_in`, `View.min_sources_unless_annotated`, `views.view_rejections` (every rejected copy with its reasons, still in the master), `views.annotation_axes`, `count_copies` (a parent level is another view, never added to child counts), `reconcile.set_scheme_of_record` and `family_level = "R3"`.

## C3. The method as coded
- **Root**: `"given"` (only if the file is rooted) | `{"edge": [u, v]}` | `{"outgroup": [species]}` | `"midpoint"` | `"min_dup"` (all tied roots, ordered by losses). A root that cannot be applied raises `RootError` with the reason. `assign_hogs` refuses to pick among tied roots: `which_root` must be given.
- **Node call**: `species_overlap` (both existing codes) or `lca`. Each node is mapped to the lowest species-tree node holding its species.
- **Support**: `min_support` = None, a number (with `support_index`), or one minimum per support value. A duplication call under it is `unresolved`. A terminal branch has no support value and is not treated as doubtful (convention of script 21).
- **HOG at X**: from the root, supported duplications mapped to X or above are cut; speciations above X are passed; the first node not cut is one group. Kinds: `hog`, `singleton`, `residual` (an unresolved node at or above X is inside). Flags: `discordant`, `polytomy`, `low_support_inside`.
- **Not grouped**: leaves of species outside X; copies that are not leaves (`not_in_tree`), never forced in and never read as a loss.
- **Ids**: scheme = `MLREC|<tree id>~<tree md5, 8 chars>|<root key>|<rule>|s<support>`; group = `<level>.e<parent>-<node>`. Every group node also carries tree md5, species-tree md5, root, rule, support, level, anchor, method version, catalogue digest. Two runs with another tree version, root, rule or threshold cannot share an id.
- **Stored**: `hog` nodes, `in_hog` (finest level), `hog_nested_in` (to the deeper level), `hog_at_tree_node`, `dup_node` for every duplication call with its position relative to `split_node`, `copy_under_dup_node`.
- **Scheme of record**: `set_scheme_of_record(g, scheme)` accepts only a stored ML-reconciliation scheme, one per tree. Views with `family_level = "R3"` read it; `view_table` has the column `group_scheme`.
- Same HOG never implies one-to-one orthology (stated in the module and in the schema): a group can hold several copies per haplotype.

## C4. Commands
```
cd F:\data\_WL_GFC_SD_closure_2026-11-29\L08_copy_catalogue_hog_graph\code
python -B fixtures\make_synth_reconcile.py
python -B -W error -m unittest tests.test_reconcile -v
python -B -W error -m unittest discover -s tests
python -B gfc_graph.py
```
```python
import gfcgraph as G
g = G.build_file(r"fixtures\synth\config.json")
G.import_tree(g, {"tree_id": "T_rec", "file": "tree_unrooted.nwk", "leaf": {"sep": "|", "species": 0, "id": 1, "og": 2},
                  "hap_of_species": {"Fix_gar": "Gar", "Fix_mac": "Mac"}, "bridge": {"file": "bridge.tsv", "from": "leaf_id", "to": "gene"}},
              r"fixtures\synth_reconcile")
st = open(r"fixtures\synth_reconcile\species_tree.nwk").read()
rows, table, stable = G.root_sensitivity(g, "T_rec", st, "NX", [{"outgroup": ["Fix_out"]}, "midpoint", "min_dup"], min_support=80)
res = G.assign_hogs(g, "T_rec", st, ["NY", "NX"], {"outgroup": ["Fix_out"]}, min_support=80, split_node="NX",
                    hap_species={"Gar": "Fix_gar", "Mac": "Fix_mac"})
G.set_scheme_of_record(g, res["scheme"]); v = G.build_view(g, G.View("r3", "R3")); G.count_copies(g, v)
G.compare_schemes(g, res["scheme"], "DBN8"); G.annotation_axes(g, view_id=v); G.gate(g)
```
No commit was made (lane rule); there is no commit id.

## C5. Synthetic tests with a known truth (pasted)
Planted history on `(((Fix_gar,Fix_mac)NX,Fix_sis)NY,Fix_out)NR`: a duplication before NR, one before NY, one between NY and NX, a Gar-only duplication, and one duplication with support 30. Expected and obtained at NX: `{gA1,gA2,mA1}`, `{gA5,mA5}`, `{gA6,mA2}` and one residual group `{gA3,gA4,mA3,mA4}`; three groups at NY, each NX group inside one of them.
```
python -B -W error -m unittest tests.test_reconcile -v
test_POS_adapter_reproduces_WL05_D2b_on_the_synthetic_tree [TestAgainstExistingWL05Code] ... ok
test_relations_between_two_partitions_on_shared_members [TestComparison] ... ok
test_NEG_duplication_with_low_support_is_unresolved_not_a_duplication [TestCoreReconciliation] ... ok
test_NEG_gene_tree_discordant_with_the_species_tree_is_flagged [TestCoreReconciliation] ... ok
test_NEG_polytomy_is_cut_and_flagged_not_resolved [TestCoreReconciliation] ... ok
test_NEG_wrong_root_does_not_recover_the_truth_and_the_table_shows_it [TestCoreReconciliation] ... ok
test_POS_calls_and_mapping_of_the_planted_history [TestCoreReconciliation] ... ok
test_POS_groups_at_the_split_node_are_the_planted_ones [TestCoreReconciliation] ... ok
test_POS_nested_membership_across_two_species_tree_nodes [TestCoreReconciliation] ... ok
test_missing_copies_are_left_out_and_the_rest_is_unchanged [TestCoreReconciliation] ... ok
test_roots_are_explicit [TestCoreReconciliation] ... ok
test_species_tree_must_be_labelled_and_unknown_species_are_reported [TestCoreReconciliation] ... ok
test_NEG_conflicting_scheme_is_reported_and_never_merged [TestGraphAssignment] ... ok
test_NEG_copies_not_in_the_tree_stay_unresolved [TestGraphAssignment] ... ok
test_NEG_no_root_is_chosen_silently [TestGraphAssignment] ... ok
test_POS_duplication_nodes_positions_and_copies [TestGraphAssignment] ... ok
test_POS_group_ids_carry_tree_version_root_rule_node_and_cut [TestGraphAssignment] ... ok
test_POS_leaves_map_to_copies_and_truth_is_recovered_in_the_graph [TestGraphAssignment] ... ok
test_POS_nested_scheme_levels_and_lift [TestGraphAssignment] ... ok
test_POS_split_fragments_and_adjacent_paralogues_keep_their_own_fate [TestGraphAssignment] ... ok
test_determinism_and_removal [TestGraphAssignment] ... ok
test_root_sensitivity_runs_the_same_extraction_under_every_root [TestGraphAssignment] ... ok
test_POS_annotation_axes_are_independent_columns [TestViewsAndAxes] ... ok
test_POS_conservative_and_inclusive_views_are_reproducible_and_keep_the_rejected [TestViewsAndAxes] ... ok
test_POS_scheme_is_named_by_the_view_and_counts_come_from_count_copies [TestViewsAndAxes] ... ok
test_POS_n_level_table_is_imported_as_a_scheme_and_compared_not_merged [TestOrthoFinderNLevelLayout] ... ok
Ran 26 tests ... OK
python -B -W error -m unittest discover -s tests   ->   Ran 145 tests ... OK      (59 + 36 + 24 + 26)
python -B gfc_graph.py                             ->   SELF-TEST PASSED (base fixture digest unchanged)
```
Cases asked for and where they are: nested membership (`test_POS_nested_*`); wrong root (`test_NEG_wrong_root...`: the planted groups come back under the outgroup root and under the truth edge, not under a root inside lineage A1, and the pair table lists the pairs that differ); missing copies (`test_missing_copies...`, `test_NEG_copies_not_in_the_tree...`); conflicting groups between two schemes (`test_NEG_conflicting_scheme...`: 11 shared members, pairs together 11 / 14 / 6 in both, one group incompatible, nothing merged); split fragments and adjacent paralogues (`test_POS_split_fragments_and_adjacent_paralogues...`); low-support duplication; discordant tree (flag `discordant` under species overlap, a duplication under the LCA rule); polytomy (cut and flagged).
**Real-example tests: none yet (part B).**

## C6. Inputs and checksums (md5)
Read-only sources of C1: `21_reconcile_family_trees.py` eb1adb948a42b47237bb85cb5819c198; `25_hog_n8_ml.py` 0f3a7d928fd2d5099ae41976483072ea; `15_hog_n8.py` ddbc79948a1b804c10827af4d89dfbe4; WL05 `d2_common.py` a5cb3106d844e9ff962b0368209a9651; `d2b_genetree_reconcile.py` 524e8acd40a5ccb15e412d4ac229cd13.
Synthetic fixture `fixtures\synth_reconcile\`: `species_tree.nwk` 45b950d7f95e393a40942c073cad5234; `tree_rooted.nwk` 48e75c68cdcf4b9c08a07083e1ee4614; `tree_unrooted.nwk` 4f86c55bd64435290232b05580967dcd; `bridge.tsv` 4c839d152614a42b6dd6d067ed747339; `truth_NX.tsv` e2a4ff4f9479af0223f99bbe1b6f0e29; `other_scheme.tsv` 8aeb264a30d93ed0b09082bb48e72e0f.
Specifications read: `D:\_APPENDUM_raw_spec_recovery_2026-11-29\` AUTHOR_HOG_CLARIFICATION, APPENDUM_00, 01, 02 (rows W32-W39, WL05, WL06), 04; EVOL execution map (reconciliation requirements: every pair call tied to its reconciled node and exact species tree; root, support, alternative topologies and stability recorded; group membership never expanded into all-pairs orthology; a duplication counted once at node grain).
Timing: the 26 reconciliation tests take 6 s; the whole suite 29-36 s (one earlier run 106 s on a busy disk). One transient read error (Errno 22) occurred once on F: during this work and did not recur.

## C7. Part B: state of the inventories when part A finished
- L12 `RESULTS\`: TREE_INPUTS, LEAF_RESOLUTION (+ other_trees, repertoire_by_source), SPECIES_TREE, ALIGNMENTS present; **WHICH_TREE_TO_USE, REPORT and RECONCILIATION_METHOD_RECOVERY absent.**
- L13 `RESULTS\`: ORTHOGROUP_HOG_INPUTS, ID_MAPPING_CHECK, TRIM16_CTL_GROUPS and a log present; **HOG_METHODOLOGY and REPORT absent.**
- L11: now holds EVIDENCE_INVENTORY, EXCLUDE_OR_CAVEAT, IDENTIFIER_CHECK and a REPORT (only IDENTIFIER_CHECK had been checked in addendum 1).
The inventories were not complete, so no family fixture was cut and nothing of part B was started.

## C8. Limits
- Validated on synthetic trees only; behaviour on trees of 400-450 leaves with 25-165 tied roots is untested.
- No tree or alignment is built: copies that are not tips of an existing tree stay `not_in_tree`. Which trees would have to be rebuilt to include them is a part-B report item.
- The script-25 cut (consensus over tied roots) is not reproduced: its labels can be imported and compared, which is how the historical groups will be confronted with the new ones.
- Reconciliation is by species overlap or LCA mapping; there is no probabilistic reconciliation, no gene-conversion model, no dating.
- A copy with several leaves in different groups gets `ambiguous` assignments, not a group.
- GENESPACE ranks, domain hits and six-frame recovery have no own loader (requirement 1): they enter through candidate tables.
- The microsynteny figure-data table (end of the end-to-end chain) is not produced yet.

## C9. Open decisions (PROPOSAL constants in `settings.py`; none approved)
1. `r3_levels`: the species-tree node(s) that define the reported HOG level(s) (N12 of the ASTRAL tree is the Gar / Mac divergence; a second deeper level for nesting?), and which species tree (ASTRAL full, ASTRAL collapsed, the WL05 topologies).
2. `r3_min_support`: the support under which a duplication call is unresolved (SH-aLRT 80 as in the W33 groups; SH-aLRT 80 and UFBoot 95 as L06 proposes; other).
3. `r3_root_rule`: the root rule of record (fewest duplications with which tie-break, outgroup, midpoint) and how tied roots are reported.
4. `r3_group_not_one_branch_side`: an imported group that is not one side of a branch is reported and kept (current); alternative: marked unresolved in R3 views.
5. Node-call rule of record: species overlap (both existing codes) or LCA.
6. Conservative view preset (gene model, or two evidence sources; ambiguity flags excluded): accept or redefine.

## C10. What the next tasks get
- **F-C04** (clusters): `view_presets`, `view_rejections`, `ranked_copies`; R3 groups under a named scheme as a colour axis via `annotation_axes`.
- **F-C05** (correspondence): `composition_edges(view, "R3:<scheme>")` with the ML scheme; composition still never builds a component.
- **F-C06** (T = M + U + D + R): `view_table` with `group_scheme`; counts per R3 group and level from `count_copies`, one level per view.
- **F-C08** (HOG / clade markers): frozen assignments through `scheme_partition(g, scheme, level)` and the per-copy table of `assign_hogs` (states assigned / not_in_tree / excluded); group nodes carry tree version, root and cut, so a marker panel can name the exact assignment it was designed on.
- **WL05 / WL06 adapter**: WL05 D2 duplication nodes can be compared with the duplication nodes computed here on the same tree file (same node numbers); records attach to `hog` nodes of the scheme of record through member genes.


---

# Addendum 4 (2026-11-29): B1 regression on historical trees, B2 tree inputs, B3 HOG stability; inventory decisions 2, 5, 6

**Status: B1, B2, B3 IMPLEMENTED_TESTED and run on the two pilot families (frozen cuts). B4 (rebuilt trees) NOT STARTED: waits for the trees. L13 decisions 1 (7-species resolved gene trees) and 3 (disagreement by cause) NOT STARTED.** No tree, alignment or OrthoFinder run; no commit; lane folder only. All family numbers are regression / method-validation counts on historical trees and an unfrozen catalogue.
Read first: `RESULTS\validation_TRIM_CTL_2026-11-29\REPORT_HOG_validation_TRIM_CTL_2026-11-29.txt`. State file for a resuming session: `RESUME_STATE.md`.

## D1. Decided settings recorded (`settings.py`, dated 2026-11-29)
ML reconciliation = R3 scheme of record; nested levels with the Gar-Mac ancestor as primary level; high confidence = SH-aLRT >= 80 AND UFBoot >= 95, weaker nodes uncertain and their descendants kept; all duplication-minimising roots with ties, plus loss-aware, midpoint and outgroup roots as sensitivity, no tied root picked; species tree pruned to the taxa present, 17 vs 13 compared; broad family boundary; build-1 / build-2 trees = regression only; schemes compared only on the shared-copy universe at equivalent nodes; GENESPACE ids only through a validated crosswalk; Pfam screen = one discovery route, never membership.

## D2. Requirements-to-code
| Requirement | Code | Tests |
|---|---|---|
| Weak node kept as uncertain, descendants never collapsed (defect found on the real TRIM tree and fixed) | `reconcile.Rooted.hogs` (enclosing-group traversal, residual kind) | `TestUnresolvedNodeDoesNotCollapseItsDescendants` |
| B1 regression against WL05 D2b and scripts 21 + 25 | `validation\b1_regression.py` (`legacy_script25` emulation, root ensembles, checkpoints per setting) | 32 checks on real trees, all equal; `TestAgainstExistingWL05Code` |
| B2 membership state, tree eligibility, export | `eligibility.py` (`membership_state`, `tree_eligibility`, `export_tree_inputs`), `validation\b2_family_repertoire.py`, `validation\cut_family_fixtures.py` | `TestMembershipAndEligibility` (3), `test_family_cuts.py` (9) |
| B3 stability in five dimensions, alternative memberships and partitions, no tied root picked | `stability.py` (`hog_stability`, `alternative_memberships`, `alternative_partitions`, `microsynteny_support`, `configurations_from_trees`) | `TestStabilityDimensions` (7), `TestStabilityOnTrees` (3) |
| Taxon panel / repertoire pruning | `GeneTree(drop_species=, drop_leaves=)` | stability and missing-copies tests |
| L13 decision 2: node equivalence, refusal, shared-universe size | `crosswalk.py` (`declare_node_taxa`, `node_equivalence_table`, `compare_schemes_at_nodes`) | `TestNodeEquivalence` (2) |
| L13 decision 5: validated GENESPACE id crosswalk | `crosswalk.genespace_id_crosswalk` | `TestGenespaceIdCrosswalk` (4: POS- unique, NEG- two genes to one id, NEG- wrong haplotype, coordinates / sequence) |
| L13 decision 6: Pfam screen never sets membership | `eligibility.membership_state` (supported = catalogue label only) | `test_membership_state_from_layers` |

## D3. Eligibility rules (PROPOSAL constants, `eligibility.ELIGIBILITY_RULES`; written into each manifest)
Not eligible, every reason listed, copy kept in the network as `not_in_tree`: copy in an excluded interval; duplicate record of one physical copy; isoform not chosen; membership rejected; no protein sequence; internal stop; more than 0.2 unknown residues; low complexity (one residue > 0.5 or fewer than 8 distinct residues); fragment (length < 0.5 x median of supported models); length outlier (> 1.8 x median: multi-domain or possibly fused, not cut into segments because no rule supports a cut); no family domain when a domain annotation exists. A copy under a spanning model of another source keeps its own model as tree input; the spanning model is never an input. Leaf ids are `L000001...` (nothing encoded); the same id in both taxon scopes.

## D4. Stability definition (`stability.py`; cut-offs PROPOSAL: stable >= 0.95, conditional >= 0.5)
A configuration = one partition under one root, topology, taxon panel and repertoire. A group is recovered in a configuration when its copies present there form exactly one whole group. Root score = share of the root configurations of the base; topology / panel / repertoire score = mean over the values of that dimension of the share of root configurations recovering the group. Core and unstable members are listed. State = stable / conditional / unstable from the lowest score. Microsynteny support (share of cross-haplotype member pairs whose loci are joined by positional evidence) is reported and never changes a group. Primary assignment of a copy = its group if identical under every base root, else `unresolved_by_root`.

## D5. Commands and measured times
```
cd F:\data\_WL_GFC_SD_closure_2026-11-29\L08_copy_catalogue_hog_graph\code
python -B validation\cut_family_fixtures.py        # once; writes fixtures\family_trim, family_ctl + SOURCES.tsv (md5 of every source)
python -B validation\b2_family_repertoire.py       # about 10 min, both families
python -B validation\b1_regression.py              # TRIM 327 s, C-type lectin 282 s; checkpoints on D:
python -B -W error -m unittest discover -s tests   # Ran 174 tests in 114.714s  OK
python -B gfc_graph.py                             # SELF-TEST PASSED
```
The grid is one-factor-at-a-time around a base setting (12-13 settings per family), not the full cross product: the full product would be several hundred settings; the reduction is stated in the report. Per setting 8-39 s on trees of 414-455 leaves with up to 437 tied roots.

## D6. Results in one table (details and caveats in the REPORT)
| | TRIM | C-type lectin |
|---|---|---|
| Regression checks equal (D2b REAL + ALL, script 21, script 25) | 16 of 16 | 16 of 16 |
| Base setting: tied roots / distinct partitions / copies with a root-stable group | 29 / 1 / 72 of 72 | 91 / 10 / 59 of 86 |
| Choices that change the groups most | node-call rule 0.96, tree 0.91-0.95, support 0.89-0.92 | tree 0.75, deepest level 0.65, node-call rule 0.61, support 0.52-0.59 |
| Choices with no or almost no effect | species tree, taxon panel, repertoire (largest cluster only) | species tree, taxon panel (0.01), repertoire |
| Stability states of the member sets seen (stable / conditional / unstable) | 8 / 4 / 17 | 22 / 10 / 61 |
| Candidate copies (Gar + Mac) / tree-eligible Gar, Mac / eligible and in no existing tree | 852 / 204, 158 / 166, 130 | 1,791 / 170, 125 / 118, 93 |
| Tree-input sequences, 17 taxa / 13 taxa | 1,872 / 1,374 | 1,333 / 1,046 |
| Excluded-interval copies flagged and out of every view | 1 | 15 (5 annotated Mac LG15 genes + 10 recovered windows) |

## D7. Tree inputs for the rebuild worker
`F:\data\_WL_GFC_SD_closure_2026-11-29\L08_copy_catalogue_hog_graph\RESULTS\tree_inputs_TRIM_CTL_2026-11-29\`
`TRIM_17taxa.faa` (md5 e0c83333f222d4211449232d2fbab85a), `TRIM_13taxa.faa` (6a780d42453da498bc670eaf31d15f4e), `CTL_17taxa.faa` (2cbf5aa433bc3d1602fd832ca6322d67), `CTL_13taxa.faa` (668c98acdf1344f99ffb3ffe16bdd3de); per family `_leaf_map.tsv` (leaf id -> sequence id, copy id, species, source, membership state, location, orthogroup, sequence md5), `_eligibility.tsv` (every candidate with its reasons), `_candidates.tsv` (one row per physical copy with all evidence columns and the raw multi-k J4 to supported members), `_copies_added_by_a_rebuild.tsv`, `_manifest.json` (rules, counts by species / source / state / location, input md5).

## D8. Limits and what did not work
- The tree-input sets are large because every panel protein of the 46 orthogroups of supported candidates is included; the build scope is an author decision.
- The length-outlier rule removes 156 C-type lectin sequences that are probably multi-domain proteins, not fused models.
- "Supported" is now the catalogue label only; orthogroup, domain, alignment and local-tree evidence give `candidate`.
- Copies without a protein (unannotated candidates, pseudogene records, WL06 H1 windows) cannot enter a protein tree: they stay `not_in_tree`.
- The outgroup root could not be applied in most historical trees (outgroup leaves not one side of a branch).
- B1 compares schemes without the node-equivalence check and without cause attribution; the 7-species resolved gene trees are not imported; the GENESPACE crosswalk was not run on real ids; the CTL consensus tree was not received; isoforms are those chosen by the panel set (no per-isoform rows); fixtures are 1.8 and 2.3 MB (above the size asked, because of two haplotypes x ~500 gene models with CDS).
- One transient read error on F: earlier in the day; none in these runs.

## D9. Open decisions
1. Build scope of the two trees (all 1,872 / 1,333 sequences or a subset by orthogroup and membership state).
2. Eligibility constants (0.5 and 1.8 x median length, domain rule) and whether multi-domain proteins are tree inputs.
3. Membership rule beyond the label (which combination of layers makes a candidate supported).
4. Stability cut-offs (0.95 / 0.5) and whether the root dimension includes midpoint and outgroup roots or only the tied roots.
5. Node-call rule: the LCA rule gives 397-575 tied roots and few root-stable groups on these trees.
6. Mapping of the WL05 categories `Gar_clade_stem` / `Mac_clade_stem` (open since addendum 1).


---

# Addendum 5 (2026-11-29 evening): orthogroup-relationship network, missing members and boundaries, coherent phylogenetic subsets, open items of addendum 4, B4 command, figure data

Second worker on this lane (the first one stopped at the end of its budget with a clean lane). Code + bounded validation on the two pilot families from the frozen cuts. No tree, no alignment, no OrthoFinder, no WSL, no git; lane folder only. **Every number on the two families is a method-validation count on an unfrozen catalogue ("real_bounded"), not a family count and not production.**

Sources (short names used in the table): EVE = `D:\_APPENDUM_raw_spec_recovery_2026-11-29\AUTHOR_DECISIONS_EVENING_2026-11-29.md`; TREE = `AUTHOR_TREE_RECONSTRUCTION_AND_HOG_DECISIONS_2026-11-29.md`; INV = `AUTHOR_ORTHOGROUP_HOG_INVENTORY_DECISIONS_2026-11-29.md`; CLAR = `AUTHOR_HOG_CLARIFICATION_2026-11-29.md`; A01 / A04 = `APPENDUM_01...` / `APPENDUM_04...`; BRIEF = the coordinator's dispatch of this session (items 1-6).

## E1. ITEM list (registered before any code of this addendum)
| Item | Exact requirement | Source |
|---|---|---|
| HOG.FC03.I01 | Orthogroup-relationship network per pilot family over ALL associated orthogroups plus recovered and unassigned candidates; it precedes any tree input | EVE PART 3 (workflow steps 1-2); BRIEF item 1 |
| HOG.FC03.I02 | Multi-k similarity edges through the L07 API: set and multiset Jaccard and directional containment at the k values L07 exposes; raw similarity, never orthology | EVE PART 3; L07 receipt section 3; BRIEF 1a |
| HOG.FC03.I03 | Reciprocal sequence coverage; without an aligner: containment-based coverage from the sparse profiles, said so; no external aligner run | EVE PART 3; BRIEF 1b |
| HOG.FC03.I04 | Pfam domain composition AND domain order (architecture strings from the domain tables L13 / L14 found) | EVE PART 3; BRIEF 1c |
| HOG.FC03.I05 | Existing evolutionary evidence as edges: leaf co-membership in the old trees, 7-species N2 HOGs, DendroBLAST groups | EVE PART 3; INV 1, 2; BRIEF 1d |
| HOG.FC03.I06 | Position: loci, and microsynteny where a table exists | EVE PART 3 step 3; CLAR table; BRIEF 1e |
| HOG.FC03.I07 | Typed edges per evidence kind between orthogroup nodes and between copy nodes; relationships supported ONLY at the domain level kept and flagged `domain_level_only`; no composite score decides anything | EVE PART 3 ("preserve all connections ... including relationships supported only at the domain level"); A01 point 2; BRIEF 1 |
| HOG.FC03.I08 | Missing members: candidates that are probable missing members of an orthogroup, each with the evidence kinds supporting the attachment and a state proposed_member / candidate / rejected; the original orthogroup assignment preserved | EVE PART 3 step 3; BRIEF 2a |
| HOG.FC03.I09 | Orthogroups that look fragmented or incorrectly separated: merge proposal with its evidence | EVE PART 3 step 4; BRIEF 2b |
| HOG.FC03.I10 | Orthogroups that mix distinct architectures or lineages: split proposal with its evidence | EVE PART 3; BRIEF 2b |
| HOG.FC03.I11 | Proposals never applied silently: revised groupings are a NEW versioned layer beside the original orthogroups; nothing reverts to the original incomplete memberships | EVE PART 3 (last paragraph); INV 2; BRIEF 2 |
| HOG.FC03.I12 | Coherent phylogenetic subsets per family instead of one alignment of all orthogroups: separate trees for distinct architectures or lineages, joint trees where homology and the question justify it; subset definition table with the reason | EVE PART 2.1, PART 3; BRIEF 3 |
| HOG.FC03.I13 | ALL eligible Gar and Mac copies retained in the tree inputs | EVE 2.1 table row 1 |
| HOG.FC03.I14 | C. fuscus and Ch. apus homologues with full eligible coverage | EVE 2.1 table row 2 |
| HOG.FC03.I15 | More distant taxa represented per relevant evolutionary lineage and paralogous group (old-tree clade / HOG / architecture class); NEVER "nearest sequence per species" | EVE 2.1 table row 3 and the sentence under the table; EVE 2.3 |
| HOG.FC03.I16 | Redundant distant sequences reduced by a documented rule (stated; PROPOSAL); list of what was reduced and why | EVE 2.1 table row 4; BRIEF 3 |
| HOG.FC03.I17 | Fragments and fused models stay in the network, tree eligibility assessed separately; uncertain candidates stay in the network without forced tree membership | EVE 2.1 table rows 5-6; TREE section 2 |
| HOG.FC03.I18 | The 156 long C-type lectin proteins (and any multi-domain protein): keep whole-protein architecture and physical copy identity; extract the individual homologous DOMAIN sequences (coordinates from the domain table) as a separate domain-level tree input; in a whole-protein alignment only where architectures are comparable | EVE 2.1 last paragraph; EVE 2.3; BRIEF 3 |
| HOG.FC03.I19 | Outputs per family in `RESULTS\tree_inputs_TRIM_CTL_2026-11-29\subsets\`: subset table, per subset the T1 FASTA (13 / 17 taxon variants where they differ), leaf map, manifest, domain-level FASTA, reduction list, sizes; the four broad FASTA kept, not renamed, with a README (repertoire, not tree input) | BRIEF 3; EVE 2.1 (T1 definition) |
| HOG.FC03.I20 | Import the 7-species resolved gene trees of the two families; tree against tree comparison | INV 1; EVE 2.3; BRIEF 4 |
| HOG.FC03.I21 | Disagreement-by-cause table per family: repertoire membership / taxon sampling / rooting / topology / grouping method; "not separable" where so | INV 3; EVE 2.3; BRIEF 4 |
| HOG.FC03.I22 | Node-equivalence check applied to every scheme comparison already produced | INV 2; BRIEF 4 |
| HOG.FC03.I23 | GENESPACE identifier crosswalk run on the REAL ids; accepted / rejected with reasons | INV 5; EVE 2.3; BRIEF 4 |
| HOG.FC03.I24 | Recovered C-type lectin consensus tree accepted as an alternative topology in the stability tables | TREE decisions table (last row), section 4 item 8; BRIEF 4 |
| HOG.FC03.I25 | LEDGER row L08 updated | BRIEF 4; A04 |
| HOG.FC03.I26 | B4 readiness: ONE command that imports rebuilt trees per subset, runs reconciliation + nested HOGs + stability + comparisons, updates the network, writes the conservative and inclusive views and the end-to-end table with microsynteny figure DATA; tested now on the historical trees cut to the same subsets | TREE section 2 steps 5-6; A01 point 5; BRIEF 5 |
| HOG.FC03.I27 | Figure DATA per subset (tables only): leaf order, clade / HOG colour keys under the scheme of record, support classes (high confidence = SH-aLRT >= 80 and UFBoot >= 95), stability state per group, Gar / Mac / outgroup tags, locus and rank per copy | EVE 2.1 (author in chat: "generate the figures as well"); TREE table (support); BRIEF 6 |
| HOG.FC03.I28 | Synthetic POS- / NEG- tests for items 1-3 and 5: missing member recovered; fragment not forced in; two orthogroups proposed for merge; one proposed for split by architecture; domain-only relationship kept and flagged; representative selection keeps a planted ancient paralogous lineage where "nearest per species" drops it; multi-domain protein contributes domain sequences only | BRIEF (tests); A04 |
| HOG.FC03.I29 | Cross-cutting: cost estimate before each step (test file <= 5 min, sensitivity step < 20 min); PROPOSAL constants in settings; no invented method id or approved threshold; no evaluative class names; family numbers labelled method-validation counts | BRIEF; A04; memory rules of the project |

## E2. Status per item
Status words: TESTED = synthetic fixture test passes; real_bounded = also run on the two pilot families from the frozen cuts (method validation, unfrozen catalogue, NOT production). Registry ids = `F:\data\_WORK_CONTROL\ITEMS.tsv` (my receipt there: `F:\data\_WORK_CONTROL\agents\FABLE_HOG\RECEIPT.yaml`).
| Item | Registry id(s) | Code | Test | Result file (real_bounded) | Status |
|---|---|---|---|---|---|
| I01 | AUTH.EVE.OG.I002, I003 | `ognet.build_network`; `validation\b5_og_network_subsets.py::load_family` | `test_ognet.TestTypedEvidence` | `RESULTS\og_network_TRIM_CTL_2026-11-29\<FAM>_nodes_*.tsv`, `_network_manifest.json` | TESTED + real_bounded |
| I02 | AUTH.EVE.OG.I001 | `ognet.kmer_similarity` (all pairs, set measures, L07 definitions), `Similarity.pair_l07` (L07 `pair_measures_k` for the retained pairs) | `test_set_measures_equal_the_L07_API_at_every_k`, `test_retained_pairs_carry_...` | `<FAM>_edges_sequences_multik.tsv.gz` (k 3-5; all k on D:), `<FAM>_edges_orthogroups_multik.tsv` | TESTED + real_bounded |
| I03 | AUTH.EVE.OG.I001 | `Similarity.coverage` (k-mer position coverage and span, both directions). **A containment-based proxy: no aligner was run** | `test_coverage_proxy_is_directional` | columns `kmer_cov_*`, `kmer_span_*` | TESTED + real_bounded (proxy) |
| I04 | AUTH.EVE.OG.I001 | `ognet.architecture`, `arch_relation`; `validation\cut_domains.py` | `test_architecture_strings_keep_order_and_collapse_repeats` | `<FAM>_nodes_sequences.tsv` (arch_ordered, arch_class), `<FAM>_edges_sequences_domain.tsv.gz` | TESTED + real_bounded; positions exist for Gar / Mac only |
| I05 | AUTH.EVE.OG.I001 | `ognet.old_tree_relations`, group schemes in `build_network` | `test_old_tree_relation_and_imported_groups_are_evolution_edges` | `<FAM>_edges_sequences_evolution.tsv`, `<FAM>_edges_orthogroups.tsv` (kind evolution) | TESTED + real_bounded |
| I06 | AUTH.EVE.OG.I001, I004 | position layer of `build_network`; `validation\cut_pangenes.py`, `b2.pangene_pairs` | fixture loci / pangene pairs in `test_ognet` | `<FAM>_edges_sequences_position.tsv.gz` | TESTED + real_bounded; see limit 3 (pangene pairs) |
| I07 | AUTH.EVE.OG.I003 | one table per kind; `og_pair_kinds`, `domain_only_pairs` | `test_one_table_per_evidence_kind_and_no_score_column`, `test_POS_domain_only_relationship_is_kept_and_flagged`, `test_NEG_related_groups_...` | `<FAM>_orthogroup_pair_proposals.tsv` (column domain_level_only) | TESTED + real_bounded |
| I08 | AUTH.EVE.OG.I004 | `ognet.evaluate_candidates` | `test_POS_missing_member_is_recovered...`, `test_NEG_fragment...`, `test_NEG_unrelated_candidate...`, `test_candidate_without_protein...` | `<FAM>_missing_members.tsv` | TESTED + real_bounded |
| I09, I10 | AUTH.EVE.OG.I005 | `ognet.propose_boundaries` | `test_POS_two_orthogroups_proposed_for_merge`, `test_POS_orthogroup_proposed_for_split_by_architecture`, `test_NEG_repeat_number_alone_is_no_split` | `<FAM>_orthogroup_pair_proposals.tsv`, `<FAM>_orthogroup_split_proposals.tsv` | TESTED + real_bounded |
| I11 | AUTH.EVE.OG.I007 (first half), AUTH.OGHOG.I002 | `ognet.revised_layer`, `attach_to_graph` (kind PROPOSAL) | `test_proposals_are_a_new_versioned_layer...`, `test_review_defects.TestProposalLayerIsNeverAHogScheme` | `<FAM>_revised_layer.tsv` | TESTED + real_bounded. Revised assignments FROM RECONCILED TREES wait for the rebuilt trees (B4) |
| I12 | AUTH.EVE.OG.I006, AUTH.EVE.TREE.I001, I010 | `subsets.define_subsets`, `in_family` | `test_separate_trees_for_distinct_architectures...`, `test_NEG_group_of_uncertain_candidates...`, `test_priority_column...` | `subsets\<FAM>_subsets.tsv`, `<FAM>_subset_links.tsv` | TESTED + real_bounded |
| I13, I14 | AUTH.EVE.TREE.I002, I003 | `subsets.select_sequences` (tiers A / B never reduced) | `test_POS_all_eligible_Gar_Mac_and_sister_species_copies_are_retained` | `<FAM>_subset_leaf_map.tsv` (tier) | TESTED + real_bounded |
| I15, I16 | AUTH.EVE.TREE.I004 | rules R1 / R2 in `select_sequences`; `nearest_per_species` only as NEG- comparison | `test_POS_planted_ancient_paralogous_lineage_is_kept_NEG_nearest_per_species_drops_it`, `test_redundant_distant_sequences_are_reduced...` | `<FAM>_reduced.tsv`, `<FAM>_exclusion_list.tsv` | TESTED + real_bounded (PROPOSAL rules) |
| I17 | AUTH.EVE.TREE.I005, HOG.AUTH.I019 | per-subset eligibility in `select_sequences`; `export_subsets` (not_in_any_tree) | `test_NEG_fragment...`, `test_every_sequence_is_in_a_tree_input_or_listed_with_a_reason` | `<FAM>_not_in_any_tree.tsv` | TESTED + real_bounded |
| I18 | AUTH.EVE.TREE.I009 | `subsets.domain_sequences` | `test_POS_multi_domain_protein_contributes_domain_sequences_only` | `CTL_domain_CTLD_GarMac.faa` + `CTL_domain_map.tsv` (and the TRIM domain file) | TESTED + real_bounded; Gar / Mac only (limit 2) |
| I19 | AUTH.EVE.TREE.I006, I007 | `subsets.export_subsets`; `b5.cost_fn` (L14 fit) | `test_files_leaf_map_manifest_and_13_taxon_variant` | `subsets\` + README in the parent folder | TESTED + real_bounded |
| I20 | AUTH.OGHOG.I001, AUTH.EVE.TREE.I011 | `validation\cut_7sp_trees.py`, `b6_open_items.seven_species` | reconciliation code is that of `test_reconcile`; no own fixture test | `validation_TRIM_CTL_2026-11-29\B6_7sp_resolved_trees_<FAM>.tsv`, `B6_scheme_comparison_at_nodes_<FAM>.tsv` | real_bounded |
| I21 | AUTH.OGHOG.I003, AUTH.EVE.TREE.I011 | `b6_open_items.run` | none (table built from tested functions) | `B6_disagreement_by_cause_<FAM>.tsv` | real_bounded |
| I22 | AUTH.OGHOG.I002, HOG.FC03.I083 | `crosswalk.compare_partitions_at_nodes`, `node_binding`; used by `b1_regression`, `b6`, `b4` | `test_crosswalk.TestNodeEquivalence` (existing) | `B1_scheme_comparison_<FAM>.tsv` (rewritten with node columns), `B1_setting_pairs_<FAM>.tsv`, B6 / B4 comparison tables | TESTED + real_bounded |
| I23 | AUTH.OGHOG.I006, AUTH.EVE.TREE.I011 | `crosswalk.genespace_id_crosswalk`; `b6_open_items.crosswalk` | `test_crosswalk.TestGenespaceIdCrosswalk` (existing) | `B6_genespace_id_crosswalk_REAL_2026-11-29.tsv`, `..._summary_...tsv` | TESTED + real_bounded |
| I24 | HOG.TREE.I054, HOG.AUTH.I017 | `b1_regression` (settings `tree__b2_GFC003_consensus__ufb95`, `support__ufb95_only`) | none | `B1_stability_groups_CTL.tsv`, `B1_alternative_partitions_CTL.tsv`, cause table (topology row) | real_bounded |
| I25 | HOG.FC03.I120 | `F:\data\_WORK_CONTROL\tools\ledger_append.py` | - | `LEDGER.tsv` row L08 | done |
| I26 | HOG.FC03.I093, HOG.TREE.I050-I053 | `gfcgraph\b4.py::process_tree`, `validation\b4_rebuilt_trees.py` | `tests\test_b4.py` (7) | `RESULTS\rebuilt_trees_TRIM_CTL_2026-11-29\TEST_on_historical_trees_cut_to_subsets\B4_*` | TESTED + real_bounded on historical trees cut to the subsets (2 subsets have such a tree) |
| I27 | HOG.FC03.I093 (figure data) | `b4.figure_tables` | `test_figure_data_tables` | `B4_figure_leaves_<FAM>.tsv`, `B4_figure_nodes_<FAM>.tsv`, `B4_figure_colour_keys_<FAM>.tsv` | TESTED + real_bounded |
| I28 | - | `fixtures\make_synth_ognet.py` | `tests\test_ognet.py` (25 tests) | - | TESTED |
| I29 | - | PROPOSAL blocks `ognet.OGNET_SETTINGS`, `subsets.SUBSET_SETTINGS`, `integrate.EVIDENCE_SETTINGS`; cost estimates in the docstrings of b5 / b6 / b4 | - | measured times in the manifests | done; see E7 (b5 was slower than estimated) |

## E3. Defects named by the independent review (2026-11-29) and coordinator notes: what was changed
| Review point | Registry id | Change | Test |
|---|---|---|---|
| 1 support default | HOG.AUTH.I010 | `reconcile.FROM_SETTINGS`, `resolve_min_support`: `assign_hogs`, `root_sensitivity`, `configurations_from_trees`, `b4.process_tree` read SH-aLRT >= 80 AND UFBoot >= 95 from `settings.r3_min_support`; `min_support=None` must be written and is logged in the ledger `hog_settings` | `test_review_defects.TestSupportDefault_HOG_AUTH_I010` (4) |
| 2 excluded copies | HOG.FC03.I071, I080 | `assign_hogs` gives a leaf on an excluded copy no group, no duplication-node link and no count; table state `excluded_interval`; scheme meta lists them; gate check **T07** | `TestExcludedCopies_HOG_FC03_I071_I080` (2) |
| 3 catalogue panel proteins | HOG.FC03.I095 | `b2.panel_gene`, `read_bed`, `in_bed`: every Gar / Mac panel protein outside the candidate tables gets its gene and coordinates (of_genes_all.tsv) and is checked against the BED before it can be a tree input; without coordinates it is NOT a tree input. Same in b5. Result: TRIM 1 and CTL 3 proteins (broad files), 12 and 2 more in the network: all outside the excluded intervals | `TestCataloguePositions...` (2: BED arithmetic; manifests carry the check) |
| 4 node equivalence | AUTH.OGHOG.I002, HOG.FC03.I083 | see I22. In `B1_setting_pairs` a pair of settings cut at non-equivalent nodes (N0, N13 against N12) is now REFUSED (counts empty, reason written) | existing `TestNodeEquivalence` |
| 5 WL05 / WL06 guards | EVOL.WL0506.I006, I036, I047 | `integrate.EVIDENCE_SETTINGS`: `allowed_measures` per dimension; `mode_column_pattern` (source columns `mode`, `sub_mode`, `*mech*` refused under any measure name); `mechanism_vocabulary` (one such value anywhere in a category column refuses the column); `spec_from_inventory` reads `reliability`, `reliability_reason`, `affected_by_assembly_duplicates`: `do_not_promote` = spec refused with a ledger row, caveats carried on every record | `test_integrate`: 3 new NEG tests (real D1 `mode` rows under three names; vocabulary in values; L11 do_not_promote / caveat rows, frozen cut `L11_inventory_reliability.cut.tsv`); 4 older expectations changed (D1 mode and POS_CLASS are no longer stored) |
| 6 proposals are not HOGs | spec 27 s.1.3, spec 16 s.1 | module text of `ognet`; `PROPOSAL_KIND`; `attach_to_graph`; `set_scheme_of_record` refuses the layer; the number of evidence kinds is stated not to be a validation | `TestProposalLayerIsNeverAHogScheme` |
| 7 loss-aware root, pruning | HOG.AUTH.I012, I014 | root specification `min_dup_min_loss`; `reconcile.prune_species_tree` applied by default in `assign_hogs`, `root_sensitivity`, `configurations_from_trees`, `b4` (a level that does not exist after pruning is an error, not a guess) | `TestRootsAndPruning_HOG_AUTH_I012_I014` (2); B1 setting `root__loss_aware_only` |
| 8 consensus tree | HOG.TREE.I054 | see I24 | - |
| 9 source-interval ambiguity | HOG.FC03.I087 | `b2.SOURCE_INTERVALS`, flag `homologous_source_ambiguous` on the copy, ledger `homologous_source_ambiguity`, column in tables, left out of the conservative view preset. Flagged: TRIM 1 copy, CTL 14 (4 annotated Mac LG11 genes + 10 recovered windows) | `test_bed_and_source_interval_checks` |
| genome v1.0.2 | coordinator note | `b2.GENOME_VERSION`, manifest key `mask_bed_of_record` (the v1.0.2 mask starts 1 bp later than the 31-Oct BED of the cut on both intervals; the run checks that the same copies are excluded under both), b5 manifest, config template (`exclusion_bed` = `D:\fClaHyb_v1.0.2_2026-11-29\MASK_INTERVALS_v1.0.2.bed`) | - |
| L14 stage-1 notes | coordinator note | design constraint 600 (CTL) / 450 (TRIM) sequences as column `size_check` (never a cap); `<FAM>_exclusion_list.tsv` for the tree driver; 13-taxon statement in the subset table header; GFC094 stays a candidate (it enters a tree only as a member of a group, never by force) | - |

## E4. Method as coded (items 1-3), in short
- **Nodes**: every candidate copy (with or without a protein), every panel protein of every orthogroup that holds a candidate (not only the 46 with a supported candidate), 300 NEG- proteins (random C. gariepinus proteins outside the network; they set the similarity floor and are never network nodes).
- **Floor**: per k, the 0.99 quantile over sequences of the HIGHEST set Jaccard to any NEG- sequence (PROPOSAL). k = 4 primary.
- **Missing member** (PROPOSAL rule, kinds named, no score): `proposed_member` = nearest neighbour inside the orthogroup at 2 or more k AND within the orthogroup's own similarity range AND closer than to its own orthogroup, AND reciprocal coverage proxy >= 0.5, AND one independent kind (same architecture / shared imported group or old-tree sister / same locus or synteny partner), no architecture conflict, not a fragment, one orthogroup only. Otherwise `candidate` (fragments: never forced into a tree) or `rejected`. A candidate without a protein is evaluated on position only and is never proposed.
- **Merge**: members of A at least as close to B as to A (k 4 and 5, share >= 0.5), comparable dominant architecture, and one existing evolutionary relation (old tree nested / interleaved, shared 7-species HOG, GENESPACE orthogroup or build-1 group). Without the evolutionary relation: `candidate_merge` (listed, not applied). **Split**: two architecture classes that differ in domain set or order (repeat number alone or a partial architecture = `architecture_variation`, no split), or two sequence components with an independent clustering separating them.
- **Revised layer** `REV|<FAM>|v1|<hash>`: merges and splits applied ONLY there; original orthogroup in every row.
- **Subsets**: connected groups under the joint rule (comparable architecture AND related in both directions AND mixing evidence). A subset is a family tree input only with a supported candidate or a Gar / Mac member carrying a family domain; `priority 1` = two or more copies in one haplotype, `priority 2` = at most one copy per haplotype (tree optional).
- **T1 selection**: tier A (Gar, Mac) all eligible; tier B (C. fuscus, Ch. apus) all eligible; tier C by R1 (species-specific expansion collapsed onto the members whose nearest relative is another species) and R2 (congeneric reciprocal pair -> one). Length rules (0.5 x / 1.8 x) are applied against the subset's OWN median.

## E5. Results on the two families (method-validation counts on an unfrozen catalogue; NOT family counts)
| | TRIM | C-type lectin |
|---|---|---|
| Network nodes (sequences / with a protein / orthogroups) | 3,872 / 3,457 / 94 | 4,465 / 3,188 / 112 |
| Orthogroups with a supported candidate / with candidates only | 44 / 50 | 44 / 68 |
| NEG- floor of set Jaccard at k = 4 | 0.017 | 0.017 |
| Orthogroup pairs: merge / candidate_merge / related_distinct / domain_level_only | 1 / 1 / 1,566 / 1,884 | 10 / 11 / 753 / 3,922 |
| Split proposals (architecture_variation only; no split applied) | 4 | 8 |
| Missing members: proposed_member (of which without any orthogroup) | 10 (0) | 11 (3) |
| Candidates kept as candidate: fragment / divergent / no protein | 37 / 245 / 43 | 51 / 204 / 118 |
| Revised layer: sequences merged / moved / recovered | 42 / 10 / 0 | 479 / 8 / 3 |
| Sequence pairs flagged domain_level_only (kept) | 62,574 | 110,537 |
| **Subsets with a tree input** (priority 1 / priority 2) | **59 (15 / 44)** | **78 (18 / 60)** |
| T1 sequences, 17 taxa: priority 1 / priority 2 | 1,187 / 533 | 1,008 / 796 |
| Largest subset (17 / 13 taxa; Gar, Mac) | TRIM_S01 543 / 392 (83, 54): LARGER than the 450 constraint, projected Galaxy 4.6 h; one coherent joint subset, not cut | CTL_S01 287 / 199 (53, 35): within 600 |
| Sequences: tree input / reduced by R1-R2 / in no tree | 1,720 / 1,261 / 468 | 1,804 / 820 / 548 |
| Groups in no tree: fewer than 4 inputs / no supported candidate and no family domain | 8 / 5 | 7 / 6 |
| Domain-level input (Gar / Mac): domain sequences / proteins / from proteins outside every whole-protein tree | 1,155 (RING, B-box, PRY, SPRY) / 361 / 27 | 560 lectin domains / 341 / 35 |
The 156 long C-type lectin sequences of addendum 4: 85 are now T1 leaves of a subset with a comparable architecture; 3 reduced by R1 / R2; 15 belong to groups without a supported candidate or a lectin domain (network only); 53 stay length outliers inside their subset (network; of the Gar / Mac ones, 12 contribute lectin-domain sequences, 2 have no lectin domain hit).

**Subset table for the tree worker (priority 1; sequences 17 taxa / 13 taxa; Gar + Mac copies).** Full table: `subsets\<FAM>_subsets.tsv`.
TRIM: S01 543 / 392 (137; joint, RING-B-box-PRY-SPRY, OG0000003 ; 0000010 ; 0000027 ; 0000072 ; 0000076 ; 0000480+0021789 ...), S02 153 / 114 (44; OG0000014), S03 124 / 88 (35; OG0000020), S04 122 / 89 (20; joint of 4 groups), S05 35 / 23 (13), S06 23 / 13 (11), S07 31 / 21 (7), S08 39 / 28 (5), S09 21 / 15 (4), S10 23 / 17 (4), S11 17 / 12 (4), S12 18 / 13 (4), S13 21 / 15 (3), S14 10 / 7 (3), S53 7 / 6 (2).
C-type lectin: S01 287 / 199 (88; OG0000013 merged with 5 small orthogroups + OG0000129), S02 76 / 51 (19; OG0000041, multi-domain), S03 60 / 41 (17), S04 112 / 83 (17), S05 122 / 94 (18), S06 28 / 19 (16), S07 63 / 51 (12), S08 53 / 42 (11), S09 29 / 19 (7), S10 10 / 6 (5), S11 19 / 13 (6), S12 15 / 11 (4), S13 18 / 13 (6), S14 19 / 13 (5), S15 14 / 10 (5), S16 33 / 27 (4), S17 30 / 24 (4), S18 20 / 16 (3).
Priority 2: 44 TRIM subsets (4-20 sequences) and 60 C-type lectin subsets (4-56 sequences), each with at most one copy per haplotype.

**Open items of addendum 4 (I20-I24).**
- 7-species resolved trees: 30 (TRIM) and 45 (CTL) trees reconciled at the node of the four Clarias. Same trees, this code against OrthoFinder's own HOGs: 1,165 of 1,205 / 1,188 pairs in common (TRIM), 170 of 180 / 196 (CTL). Build-2 ML groups against these trees: 447 of 1,435 / 544 (TRIM, 68 shared copies), 27 of 78 / 42 (CTL, 55 shared copies).
- Disagreement by cause (pairs affected; `B6_disagreement_by_cause_<FAM>.tsv`): TRIM: support rule 1,370, topology build 2 vs build 1 191 (not separable from the model), taxon sampling 17 -> 7 taxa 55, grouping method 4 (script 25) and 63 (OrthoFinder), rooting 0, repertoire 357 pairs not comparable. CTL: support rule 88, rooting 85, repertoire 0, grouping method 10 and 36, topology ML vs consensus 3 (build 2 vs build 1: 11), taxon sampling 4. The causes are not additive; rows that change two things say "not separable".
- Node equivalence: every comparison of B1, B6 and B4 passed the check on the shared taxa (the four Clarias) or is refused; the level settings N0 and N13 are refused against N12.
- GENESPACE crosswalk, real ids: 47,960 ids of both haplotypes, all accepted; 2,045 through the ':' / '/' rule (1,029 Gar, 1,016 Mac), every one unique on both sides with agreeing coordinates; 0 rejected (the 4 ids per haplotype that L13 could not resolve, `cdkn2a/b`, `il17a/f1` ..., are among the accepted).
- CTL consensus tree: it carries one support value (UFBoot), so the 80 / 95 rule cannot be applied to it; it enters the stability table read with UFBoot >= 95 beside the ML tree read with the same rule. Member sets seen: 97 (21 stable, 11 conditional, 65 unstable; the topology dimension now has four values).
- B4 command on the historical trees cut to the subsets: see E6.

## E6. B4 command, tested on the historical trees cut to the subsets
`python -B validation\b4_rebuilt_trees.py --trees-dir <folder with <subset_id>*.treefile [and *.contree]> [--label NAME]` (one command; leaf labels = the leaf ids of the subset FASTA). Test: `--make-test-trees` prunes the build-2 trees (and the CTL consensus) to the leaves of each subset; only TRIM_S01 (211 of 543 leaves) and CTL_S01 (256 of 287) hold such a tree.
| | TRIM_S01 | CTL_S01 |
|---|---|---|
| Roots run (tied fewest-duplication + loss-aware + midpoint) / distinct partitions | 44 / 1 | 139 / 9 |
| Configurations (root x topology x panel x repertoire) | 83 | 429 |
| Root-stable groups at N12 / copies in them / unresolved by root | 8 / 66 / 0 | 27 / 55 / 22 |
| Member sets stable / conditional / unstable | 8 / 0 / 0 | 23 / 6 / 42 |
| Copies counted, inclusive / conservative view | 66 / 46 | 55 / 38 |
| GENESPACE pangene partner of the grouped copies: in the same group / in another group / partner not grouped / no partner | 12 / 0 / 3 / 51 | 37 / 10 / 3 / 5 |
| Seconds for the family | 52-75 | 155-165 |
The outgroup root could not be applied (no T. rosablanca leaf, or not one branch side): listed, replaced by nothing. At the deepest level N0 almost no group is root-stable on these trees (as in B1). The end-to-end table has one row per candidate copy (852 TRIM, 1,791 CTL) with tree state `leaf of a subset tree` / `tree input, no tree delivered` / `not a tree input (network only)`.

## E7. Commands and measured times
```
cd F:\data\_WL_GFC_SD_closure_2026-11-29\L08_copy_catalogue_hog_graph\code
python -B validation\cut_domains.py ; python -B validation\cut_7sp_trees.py ; python -B validation\cut_pangenes.py    # once (frozen cuts)
python -B validation\b2_family_repertoire.py            # broad repertoire, 10 min
python -B validation\b5_og_network_subsets.py           # network -> proposals -> revised layer -> subsets; TRIM 11 min, CTL 16 min (machine shared with other workers)
python -B validation\b1_regression.py ; python -B validation\b6_open_items.py     # B1 with node checks; 7-species trees, causes, crosswalk (32 s)
python -B validation\b4_rebuilt_trees.py --trees-dir DIR --label NAME
python -B -W error -m unittest discover -s tests ; python -B gfc_graph.py
```
b5 was estimated at 2-5 min per family and took 11-16 min: the network step (305-470 s) and the subset definition (67-254 s) are the slow parts (per-pair L07 calls and many small matrix slices), on a machine running other jobs. Still under the 20-minute budget; not optimised.

## E8. Limits and what did not work
1. **No aligner**: "reciprocal coverage" is the k-mer proxy. A divergent homologue shares few 4-mers: `domain_level_only` and `divergent` rows are where an alignment would say more.
2. **Domain positions exist for Gar and Mac only** (InterProScan); C. fuscus has accession sets, the 14 other taxa nothing. Architecture of an orthogroup is therefore read from its Gar / Mac members; the domain-level FASTA holds Gar / Mac domains only. The outgroup proteins need a domain scan (Galaxy) before a lectin-domain tree with outgroups can be built.
3. The pgID column of the L13 table is per haplotype and not comparable (0 shared pgID in TRIM): found late. `cut_pangenes.py` now cuts the Gar-referenced pangene table (73 TRIM and 125 CTL positions with both haplotypes); the B4 tables use it; **the b5 network on disk was built before this fix** (its position layer holds loci and the L07 one-to-one pairs: 46 TRIM, 58 CTL supported pairs) and has to be rerun to add the pangene pairs.
4. Rules R1 / R2 are conservative: they remove 1,261 (TRIM) and 820 (CTL) distant sequences but TRIM_S01 stays above the 450 constraint. It is one joint subset because its orthogroups are mixed in the old tree and by similarity; cutting it would be arbitrary, so it is delivered whole with its projected time.
5. Many subsets (44 TRIM, 60 CTL) hold at most one copy per haplotype: they come from the broad candidate set (every gene with a family domain). They are marked priority 2; whether they get a tree is a decision.
6. A reciprocal "moved member" between two orthogroups that are also proposed for merge is redundant (e.g. CTL OG0000013 / OG0020684); harmless in the revised layer.
7. The CTL stability states changed against addendum 4 (22 / 10 / 61 -> 21 / 11 / 65) because the consensus topology and the UFBoot-only reading were added to the topology dimension.
8. The 7-species trees have no support values: read without a threshold (explicit).
9. `subsets\` holds 9 stale C-type lectin files of the first run (list in `subsets\STALE_FILES_not_in_manifest_2026-11-29.txt`); the removal was refused by the safety check, so they are for the user to delete. Only files named in `<FAM>_subsets_manifest.json` belong to the current run.
10. Not done: no fixture test of its own for b6 (it combines tested functions); the stress on trees larger than 455 leaves; an optimisation of b5.

## E9. Open decisions (PROPOSAL constants; none approved)
1. Missing-member rule and its constants (`OGNET_SETTINGS`: nn_min_ks 2, within_range_quantile 0.05, cov_min 0.5).
2. Merge rule (share 0.5 + one evolutionary relation) and whether `candidate_merge` pairs are applied.
3. Joint rule of the subsets (0.5 related, 0.2 mixing) and whether TRIM_S01 is built whole (4.6 h projected on Galaxy) or the author names a biological cut.
4. Redundancy rules R1 / R2; whether C. dussumieri (inside the Gar-Mac ancestor clade) gets full coverage like C. fuscus and Ch. apus.
5. Priority-2 subsets: trees or not.
6. Domain scan of the outgroup proteins for the lectin-domain tree; minimum domain length (0.5 x median).
7. Allowed-measure lists and mode vocabulary of the WL05 / WL06 adapter (`EVIDENCE_SETTINGS`); is WL06 `POS_CLASS` a positional label that should be storable under another name.
8. Support rule for a tree with one support value (consensus): UFBoot >= 95 used here.


---

# Addendum 6 (2026-11-30): B4 node fix. A level that is not a node of the pruned species tree is NOT_ASSESSABLE, said, never replaced

Third worker on this lane. Code + fixture tests + reruns of the staged subset trees (reading existing trees; no tree, alignment, WSL, Galaxy, git or install). Edits only under `code\`; copies of the six files before the change: `D:\_tmp_hog_b4_fix_2026-11-30\before\`. **Every count on the subsets is a method-validation count on an unfrozen catalogue (real_bounded), not a family count.** State file: `RESUME_STATE.md`, section "B4 node fix".

## F1. Defect and cause
`python -B validation\b4_rebuilt_trees.py --trees-dir D:\_WL_tree_rebuild_TRIM_CTL_2026-11-29\b4_diag\TRIM_S06 --family TRIM` stopped with `ValueError: N12 is not a node of the species tree` (`reconcile.py::Rooted.hogs`, reached from `b4.py::process_tree` -> `stability.py::configurations_from_trees` -> `reconcile.partition_of`). Three subsets of 17 stopped (CTL_S06, CTL_S09, TRIM_S06).
Cause, confirmed by printing the pruned species tree of every configuration: the level N12 exists in the tree as delivered of all three subsets. The command adds a stability configuration of the repertoire dimension, `copies_of_the_existing_trees_only`, which drops every leaf whose catalogue copy is not a leaf of the existing build-2 trees. In these three subsets no Gar or Mac copy is such a leaf (16 of 16, 7 of 7 and 11 of 11 copies dropped) and there is no C. fuscus leaf. Below N12 only Ch. apus and C. dussumieri are left, the species tree pruned to that configuration loses N12 (and N14; the node left is N13), and the level was still requested by its name. `process_tree` checked the level against the tree as delivered only. The 13-taxon panel is not the cause (N12 = Gar + Mac exists there); the node-equivalence table is not involved.
| Subset | Leaves | Taxa (leaves) |
|---|---|---|
| CTL_S06 | 28 | C. gariepinus 7, C. macrocephalus 9, Ch. apus 7, C. dussumieri 2, A. melas 1, P. hypophthalmus 1, S. meridionalis 1 |
| CTL_S09 | 29 | C. gariepinus 6, C. macrocephalus 1, Ch. apus 6, C. dussumieri 4, S. aristotelis 4, P. hypophthalmus 2, T. fulvidraco 2, A. melas 1, H. wyckioides 1, I. furcatus 1, N. graeffei 1 |
| TRIM_S06 | 23 | C. gariepinus 6, C. macrocephalus 5, Ch. apus 5, C. dussumieri 4, I. furcatus 1, P. lineatus 1, S. meridionalis 1 |
A second case of the same kind was found among the 14 subsets that "ran": CTL_S10 (10 leaves, Clarias and Channallabes only) exited 0 with no scheme and no group, because N0 is not a node of its pruned tree and the command only handled a missing N12.

## F2. Rule (`gfcgraph.reconcile.resolve_level(reference, level, tree, taxa)`)
A requested level (a node name of the reference species tree) is assessable in the species tree pruned to the taxa of one gene tree when
(a) two or more child lineages of the level keep a taxon there (the split itself is sampled), and
(b) that tree has a node whose descendant taxa, restricted to the taxa both trees sample, are the same non-empty set as those of the level (the existing rule of `crosswalk.equivalent`).
The node is then used: `present` when it carries the same name; `mapped_equivalent` when it carries another name (only possible with a species tree whose nodes are named differently; the mapping is written in `rule`). Otherwise the level is `NOT_ASSESSABLE` for that tree, or for that stability configuration, with the reason, the lineages without a taxon and the missing taxa. No group is made at such a level; the node that holds the remaining taxa is a shallower split and never stands in for it; the other levels are still assigned. A stability configuration that is NOT_ASSESSABLE gives no partition and does not enter any score.
Unchanged: groups are cut at named species-tree nodes, nested, with the Gar-Mac ancestor N12 as primary level; high confidence = SH-aLRT >= 80 AND UFBoot >= 95; every root of the ensemble is run and none is picked (a copy whose group changes with the root is `unresolved_by_root`).

## F3. Files and lines changed
| File | Lines | Change |
|---|---|---|
| `gfcgraph\reconcile.py` | 174-219; 360 | `NOT_ASSESSABLE`, `resolve_level` (new); comment in `Rooted.hogs` (it still refuses a node that does not exist) |
| `gfcgraph\stability.py` | 175-192, 205 | `configurations_from_trees`: level resolved per configuration; NOT_ASSESSABLE -> row in `skipped` (state, level, taxa_missing, reason), no partition |
| `gfcgraph\b4.py` | 8-14, 59-73, 108-110, 121, 123 | `process_tree`: assigns the levels that are nodes; returns `level_states`, `levels_assigned`, `primary_level`, `primary_level_requested`, `not_assessable`; copies column `group_<level>` = NOT_ASSESSABLE; scheme meta `levels_requested`, `levels_not_assessable` |
| `gfcgraph\__init__.py` | 16 | exports `NOT_ASSESSABLE`, `resolve_level` |
| `validation\b4_rebuilt_trees.py` | 14-18, 91, 118-134, 138-139, 145-154, 197, 226 | second call "N0 alone" removed; new table `B4_level_assessability_<FAM>.tsv` (always written); columns `levels_not_assessable`, `configurations_not_assessable` in `B4_trees` and `B4_stability_groups` only when a subset has such a case; comparison rows at a NOT_ASSESSABLE level say so |
| `tests\test_b4.py` | 56-59; 77-181 | one earlier expectation changed (tree without one side of NY: NX is now assigned and NY NOT_ASSESSABLE; it returned no scheme); class `TestB4NodeFix_2026_11_30` (5 tests) |

## F4. Tests (fixtures; `cd code`)
`python -B -W error -m unittest tests.test_b4.TestB4NodeFix_2026_11_30 -v`: 5 tests OK, 9 s (18 s with start-up).
| Test | Shows |
|---|---|
| `test_NEG_tree_that_lacks_one_side_of_a_deeper_split_is_NOT_ASSESSABLE_there_POS_groups_at_the_Gar_Mac_level` | tree without Fix_sis: NY NOT_ASSESSABLE (missing taxon named), no group stored at NY, `group_NY` = NOT_ASSESSABLE in every row; NX groups equal those of NX asked alone, and equal the planted groups under the outgroup root; gate passes |
| `test_NEG_primary_level_absent_is_said_in_every_row_and_never_renamed` | tree without Fix_mac: NX NOT_ASSESSABLE, groups stored at NY under the name NY, `group_NX` = NOT_ASSESSABLE |
| `test_NEG_stability_configuration_without_one_side_of_the_split_no_longer_stops_the_run` | the shape of the three subsets: a repertoire without Fix_mac leaves; `Rooted.hogs` still raises; `configurations_from_trees` returns no partition and one NOT_ASSESSABLE row; the other level is still assessed; `process_tree` stores the planted groups |
| `test_POS_tree_where_every_level_exists_is_unchanged` | all levels `present`, same columns, and every configuration equals the direct cut (`Rooted.hogs`) on the same pruned tree and root |
| `test_node_equivalence_between_the_13_and_the_17_taxon_pruned_trees` | real 17-species tree pruned to 13 taxa: N0, N12, N15 equivalent under the same names; N13, N14 NOT_ASSESSABLE (missing Ch. apus, C. dussumieri); a tree with other node names gives `mapped_equivalent` N12 -> X12; the taxa of the three subsets: N12 present at 17 and 13 taxa, NOT_ASSESSABLE without Gar and Mac leaves |
Related test files (`test_b4`, `test_review_defects`, `test_stability_eligibility`, `test_crosswalk`): 42 tests OK in 22 s. Whole suite: 224 tests OK in 238 s before the fifth test was added (machine busy); self-test `python -B gfc_graph.py` PASSED.

## F5. Regression on the subsets that ran before the fix
Each staged subset rerun alone with the fixed code (as `l14_22_b4_bisect.py`; one run measured first: 26 s; all: 26-82 s each, 15 min) and every B4 table compared by md5 with the table written before the fix (`RESULTS\rebuilt_trees_TRIM_CTL_2026-11-29\L14_diag_<subset>` against `B4fix_<subset>`). Script and table: `D:\_tmp_hog_b4_fix_2026-11-30\regress.py`, `regression_per_subset.tsv`.
- **13 of 14 subsets: 9 of 9 tables byte-identical, run info equal apart from seconds** (CTL_S12, S15, S16, S17, S18; TRIM_S07, S09, S10, S11, S12, S13, S14, S53). The new table `B4_level_assessability` is one more file.
- **CTL_S10: all 9 tables differ, by the rule.** Before: no scheme, no group. Now: N0 NOT_ASSESSABLE (only one of the 8 lineages of N0 has a taxon), N12 assigned: 1 root-stable group of 4 copies (2 Gar + 2 Mac), stable; 17 roots, 1 partition.

## F6. The three subsets after the fix (`B4fix_CTL_S06`, `B4fix_CTL_S09`, `B4fix_TRIM_S06`)
N0 and N12 are both `present` in the tree as delivered. In all three the configuration `ML | all taxa | copies_of_the_existing_trees_only` is NOT_ASSESSABLE at N12 (lineage N15 without a taxon; missing C. fuscus, C. gariepinus, C. macrocephalus): the repertoire dimension holds its base value only.
| | CTL_S06 | CTL_S09 | TRIM_S06 |
|---|---|---|---|
| Catalogue copies that are leaves (Gar / Mac) | 16 (7 / 9) | 7 (6 / 1) | 11 (6 / 5) |
| Roots run / distinct partitions over roots | 15 / 6 | 39 / 6 | 7 / 1 |
| Configurations | 51 | 117 | 33 |
| N12: root-stable groups / copies assigned / unresolved_by_root | 1 (one Gar copy) / 1 / 15 | 0 / 0 / 7 | 4 / 11 / 0 |
| N12 groups | 1 Gar (stable) | none | 3 Gar + 2 Mac (conditional); 3 Mac (stable); 2 Gar (conditional); 1 Gar (stable) |
| N0: root-stable groups | 0 | 0 | 1 group of the 11 copies |
| Member sets seen: stable / conditional / unstable | 1 / 3 / 20 | 0 / 2 / 10 | 2 / 2 / 5 |
Check of the one command on all 17 staged trees (`--trees-dir D:\_WL_tree_rebuild_TRIM_CTL_2026-11-29\b4_trees --label B4fix_all17_check`): exit 0, 114 s, 17 schemes stored. It is a check of the command, not the run of record.

## F7. Rerun B4 on everything
```
cd F:\data\_WL_GFC_SD_closure_2026-11-29\L08_copy_catalogue_hog_graph\code
python -B validation\b4_rebuilt_trees.py --trees-dir D:\_WL_tree_rebuild_TRIM_CTL_2026-11-29\b4_trees --label <NAME>      # both families; --family TRIM | CTL for one
```
Read `B4_level_assessability_<FAM>.tsv` first: every row that is not `present` is a level or a stability configuration that was not assessed, with its reason.

## F8. Left open
1. `reconcile.assign_hogs` (one stored root) still raises a stated ValueError for a level absent after pruning (a test expects it), and `root_sensitivity` still stops in `Rooted.hogs`. B4 does not use them. Not changed.
2. The repertoire configuration `copies_of_the_existing_trees_only` is still built when it removes every Gar and Mac leaf (its guard asks for 4 leaves left). It is now listed NOT_ASSESSABLE. Whether it should be built for subsets made only of new copies is a decision.
3. When the primary level N12 itself is not a node of a subset tree, the scheme is stored at the last assessable level under its own name (N0), as before the fix, with `group_N12` = NOT_ASSESSABLE. No staged subset has this shape. Whether such a scheme can be of record is a decision.
4. CTL_S06 and CTL_S09: almost every copy is `unresolved_by_root` (6 distinct partitions over the roots). This comes from the trees, not from the fix.
5. The folders `B4fix_<subset>` (17) and `B4fix_all17_check` under `RESULTS\rebuilt_trees_TRIM_CTL_2026-11-29\` are test outputs of this addendum.

## F9. Work-control entries (plain lines; not applied: `apply_receipts.py` and `build_work_control.py` were not run; no new item id was created)
item_id: HOG.FC03.I093
status: TESTED
code_ref: code\gfcgraph\b4.py::process_tree; code\validation\b4_rebuilt_trees.py::run_family
test_ref: code\tests\test_b4.py::TestB4NodeFix_2026_11_30
result_ref: F:\data\_WL_GFC_SD_closure_2026-11-29\L08_copy_catalogue_hog_graph\RESULTS\rebuilt_trees_TRIM_CTL_2026-11-29\B4fix_all17_check
evidence_kind: real_bounded
limitation: check run on the 17 staged subset trees, unfrozen catalogue; the run of record on all rebuilt trees is for the waiting agent

item_id: HOG.AUTH.I014
status: TESTED
code_ref: code\gfcgraph\reconcile.py::resolve_level; code\gfcgraph\stability.py::configurations_from_trees
test_ref: code\tests\test_b4.py::TestB4NodeFix_2026_11_30.test_node_equivalence_between_the_13_and_the_17_taxon_pruned_trees
result_ref: F:\data\_WL_GFC_SD_closure_2026-11-29\L08_copy_catalogue_hog_graph\RESULTS\rebuilt_trees_TRIM_CTL_2026-11-29\B4fix_all17_check\B4_level_assessability_CTL.tsv
evidence_kind: real_bounded
limitation: a level absent after pruning is NOT_ASSESSABLE in B4; assign_hogs and root_sensitivity still stop with an error

proposed_item: B4 node fix 2026-11-30, a requested ancestral level that is not a node of the pruned species tree is written NOT_ASSESSABLE with reason and missing taxa, other levels assigned, no node substituted
proposed_item_status: TESTED
proposed_item_code_ref: code\gfcgraph\reconcile.py::resolve_level
proposed_item_test_ref: code\tests\test_b4.py::TestB4NodeFix_2026_11_30
proposed_item_result_ref: D:\_tmp_hog_b4_fix_2026-11-30\regression_per_subset.tsv
proposed_item_evidence_kind: real_bounded
proposed_item_note: not registered; to be given an id by the coordinator


# Addendum 7 (requests of 1 Dec, run on 2026-11-30 local clock): long spliced alignment rule (HOG.FC03.I065); group provenance table for the figure lane

Fourth worker on this lane. Code + fixture tests + reruns on existing inputs (no tree, no alignment, no WSL, no Galaxy, no git, no install; `apply_receipts.py` and `build_work_control.py` not run). Edits only under `code\`; copies of the six files before the change: `D:\_tmp_hog_requests_2026-12-01\before\` (md5 in `MD5_before.txt`; after: `..\MD5_after.txt`). Files were replaced in one window of 7 s (04:28:42-04:28:49), in the order invariants, settings, copies, b4, b4_rebuilt_trees, tests. **Every count is a method-validation count on an unfrozen catalogue (real_bounded), not a family count.** State file: `RESUME_STATE.md`, section "Requests of 1 Dec (long alignments; group provenance)" (same content).

## G1. Files and lines changed (all under `code\`; no public signature and no existing column changed)
| File | Lines | Change |
|---|---|---|
| `gfcgraph\settings.py` | 28-40 | new settings `long_spliced_alignment_max_span_bp` (30000) and `long_spliced_alignment_rule` (source of the value, what it applies to, strict comparison) |
| `gfcgraph\copies.py` | 15-21 (module text); 203-207; 287; 291-323; 333; 351; 359-367; 369; 393; 399-403; 410 | rule f: `build_copies` takes long records out before `source_loci`; new `LONG_FLAG`, `is_long_spliced_alignment(record, settings)`, `_long_alignment_rows`; `_finalize(graph, prov, exclusion, long_rows=())` writes the long rows as excluded rows with the rule in `exclusion_names`, the exclusion-ledger row and the merge-ledger decision |
| `gfcgraph\invariants.py` | 70-71, 73 | I11: excluded if and only if in a BED interval or a long row whose rule is named in `exclusion_names` |
| `gfcgraph\b4.py` | 15-19 (module text); 164-276 | new `PROVENANCE_COLUMNS`, `group_provenance(...)`; `process_tree` and `figure_tables` untouched |
| `validation\b4_rebuilt_trees.py` | 19-23; 26; 51-79; 100; 125; 149-150; 170-171; 235; 256; 262 | new `_md5`, `find_model(tree_path, extra_dir=None)`; `run_family(..., model_reports_dir=None)` (optional, last); new table `B4_group_provenance_<FAM>.tsv`; new optional argument `--model-reports-dir` |
| `tests\test_family_cuts.py` | 53-68; 72-77; 82-87 | the two expected count tuples follow the rule (earlier values kept as `expected_rule_off` and tested with the rule off); one new test per family |
| `tests\test_long_alignment.py` (new, 134 lines) | | 9 tests |
| `tests\test_group_provenance.py` (new, 133 lines) | | 7 tests |
| `validation\r1_long_alignment_family.py` (new, 155 lines) | | the catalogue step on the chromosomes of one family label, rule off against rule on, with a setting sweep |

## G0. For the tree lane
**TREE LANE (L14): SAFE TO (RE)RUN B4 NOW.** The code was replaced on 2026-11-30 between 04:28:42 and 04:28:49 local time (9 files, 7 s). Any B4 run STARTED BEFORE 04:29 used the earlier code: this is the case of `L14_RECORD_T1_17taxa_2026-11-30` (TRIM 03:52, CTL 04:21), `L14_T2_2026-11-30` (04:27) and `L14_13taxa_2026-11-30` (04:29): they hold no `B4_group_provenance_<FAM>.tsv` and their catalogue is the one before the long-alignment rule. Rerun them with the same command, plus `--model-reports-dir D:\_WL_tree_rebuild_TRIM_CTL_2026-11-29\galaxy_runs` (the 10 trees built on Galaxy have their IQ-TREE report there; without it their model is written `not_recorded`). Check of a run made with the new code: `B4_group_provenance_<FAM>.tsv` exists and `B4_run_info_<FAM>.json` has `catalogue_digest` 110ea5d3cd12... (TRIM) / 6b88ae2c91d0... (CTL); before: e8d0c280ecf6... / 898695f9e2f1....

**What a rerun changes (measured on the 17 staged subsets, each alone, against `B4fix_<subset>`):** the GROUPS do not change. 8 of the 10 existing tables are byte-identical in all 17 subsets (`B4_copies`, `B4_stability_groups`, `B4_trees`, `B4_views`, `B4_scheme_comparison_at_nodes`, `B4_figure_nodes`, `B4_figure_colour_keys`, `B4_level_assessability`). `B4_end_to_end` differs in 17 of 17 and `B4_figure_leaves` in 8 of 17 (column `rank_on_chromosome` only), both because of request 1. One new file per family (request 2). With the rule switched off the same code gives 10 of 10 tables byte-identical in 17 of 17 subsets.

## G2. Request 1: long spliced alignments (item HOG.FC03.I065)
Setting: `gfcgraph\settings.py` `long_spliced_alignment_max_span_bp = 30000` + `long_spliced_alignment_rule` (source: author decision, check pack X001 check 3 / D04 / D10, as quoted in `L23_W38_followup\RESULTS\REQUEST_for_coordinator_L08_long_spliced_alignment_2026-11-30.md`). `None` or `0` = rule off.
Rule (`gfcgraph\copies.py`, rule f; `is_long_spliced_alignment`, `_long_alignment_rows`, `build_copies`, `_finalize`): an alignment or candidate record (kind not in `exclusive_kinds`; never a LiftOn / BRAKER3 model or a pseudogene record) with span = end - start + 1 > 30,000 leaves the record list BEFORE chaining, merging and the bridging rule. It merges with nothing, bridges nothing, flags nothing. It stays in the copy table as its own row: `excluded = True`, flag `long_spliced_alignment`, `exclusion_names` = `rule:long_spliced_alignment (span <n> bp > 30000)`, one row in the exclusion ledger (`interval` = `rule:long_spliced_alignment`, with the copies under it) and in the merge ledger (`decision` = `core_of_excluded_long_spliced_alignment`). Long records of one locus (reciprocal overlap >= 0.5) are one row. Invariant I11 (`invariants.py`) now reads: excluded if and only if in a BED interval OR a long row.
No signature and no column changed. Because the row is `excluded`, every reader that skips excluded copies skips it; its texts still say "excluded assembly interval" and then name the rule (wording not changed: existing output).

## G3. Hatching enzyme, before and after
**Hatching enzyme (label GFC089), catalogue step on its four chromosomes (C_gar_LG02, C_gar_LG03, C_mac_LG08, C_mac_LG14), real inputs of the config template, before (rule off) against after (30 kb).** `python -B validation\r1_long_alignment_family.py` (382 s: cut of the evidence files 99 s, four builds 11-37 s each, exports). Tables: `RESULTS\long_alignment_rule_GFC089_2026-12-01\`; cut inputs and both exports: `D:\_WL_GFC_SD_closure_2026-11-29_data\L08_long_alignment_rule\GFC089\`.
| | before | after |
|---|---|---|
| GFC089 copies in the conservative view (Gar / Mac) | 13 / 16 | 13 / 16 |
| GFC089 copies in the inclusive view (Gar / Mac) | 14 / 18 | 14 / 18 |
| the 80,822-bp alignment C_gar_LG03:1,614,003-1,694,824 (7 raw miniprot records, one per target protein) | a copy row, not excluded, class unannotated candidate, flag `overlaps_other_copy`, no label | a row, excluded, flag `long_spliced_alignment`, reason "span 80822 bp > 30000 (longest of 7 records)" |
| the 4 copies it overlaps (LOC128518828; pseudogene record 1,688,018-1,689,225 = LOC128518801; LOC128519576; the 375-bp candidate) | each flagged `overlaps_other_copy` | no flag |
| long rows on the four chromosomes / alignment records in them | 0 | 718 / 1,635 |
| copies flagged `spanned_by_long_alignment` on the four chromosomes | 62 | 33 |
The conservative view of the family does NOT change. What the request expected (the chimera dropped by the bridging rule and the copies under it flagged out of the conservative view) is not what the catalogue did on these inputs: the coding blocks of the chimera cover less than half of each copy, so it was not "bridging"; it survived as an unlabelled copy row (case (a) of the request), and LOC128518828 and LOC128518801 were in the conservative view before as well. Sweep on the same cut: 20 kb 1,095 long rows; 30 kb 718; 50 kb 372; the GFC089 counts are 13 / 16 at each setting.

## G4. The two pilot families
**The two pilot families change (frozen cuts, `b2_family_repertoire`; not asked for, found by the regression).** They hold candidate rows longer than 30 kb (L13 candidate rows and WL06 H1 rows; kind `candidate`):
| | TRIM | C-type lectin |
|---|---|---|
| long rows (anchor: L13 candidate / WL06 H1) | 21 (7 / 14) | 90 (57 / 33); longest 3,899,014 bp |
| of them a copy row before / a row only now (their records were merged into or linked to other copies) | 12 / 9 | 32 / 58 |
| catalogue copies in the manifest | 852 -> 861 | 1,791 -> 1,850 |
| copies flagged `spanned_by_long_alignment` | 104 -> 45 | 703 -> 291 |
| copies passing the conservative filter (whole cut) | 475 -> 511 (+36, none lost) | 589 -> 756 (+167, none lost) |
| tree-eligible copies (Gar / Mac); leaf ids and sequences | 204 / 158; identical | 170 / 125; identical |
| long rows whose membership state was `supported` | 5 | 29 |
Tree inputs are therefore the same (no subset FASTA can change; B5 was not rerun). `tests\test_family_cuts.py`: the two expected count tuples were updated (old values kept in the file and tested with the rule off).

## G5. Request 2: provenance of each group (for the figure lane L22)
New function `gfcgraph\b4.py::group_provenance(graph, tree_id, species_tree, result, roots, outgroup, max_tied, high, tree_file, tree_file_md5, model, model_source)` and `PROVENANCE_COLUMNS`; `validation\b4_rebuilt_trees.py` writes one more table per family and has one optional argument `--model-reports-dir`. Nothing is stored in the graph; no existing table changes.
**File: `RESULTS\rebuilt_trees_TRIM_CTL_2026-11-29\<run folder>\B4_group_provenance_<FAM>.tsv`** (FAM = TRIM | CTL; same folder as `B4_copies_<FAM>.tsv`; lines starting with `#` are comments). One row per stored group x level. Columns, in order:
`subset_id, tree_id, scheme, level, level_is_primary, group, n_copies, copies, gene_tree_node_id, node_definition, node_index_in_tree_file, node_label_in_tree_file, node_side, node_leaf_set_md5, node_n_leaves, node_leaves_not_in_group, node_is_smallest_side_holding_the_copies, branch_above_node, SH_aLRT, UFBoot, meets_high_confidence, high_confidence_rule, n_roots_run, n_roots_with_group, stable_under_roots, roots_with_group, node_is_reconciliation_anchor_in_n_roots, anchors_over_roots, group_kind_over_roots, cut_above_group_over_roots, group_stability, min_support_of_the_scheme, substitution_model, model_source, tree_file, tree_file_md5, tree_md5_as_imported, species_tree_md5_pruned, catalogue_digest, consistency`
- Join to `B4_copies`: (`subset_id`, `level`, `group`) = (`subset_id`, `level`, `group`) at the primary level; at another level L the group id is in the column `group_<L>` of `B4_copies`. `copies` = the member copies joined by `;`.
- `gene_tree_node_id` = `<subset>:<first 12 of node_leaf_set_md5>`; the md5 is of the sorted leaf labels (as imported: `Species|leaf id|subset`) on the group's side of the branch. `node_index_in_tree_file` joins `B4_figure_nodes.node_index`; `node_label_in_tree_file` is the label of that node in the tree file. The node is the anchor of the reconciliation when it is the same branch under every root (`node_definition`); the whole tree when the anchor is the root of every reading; else the smallest branch side that holds the copies.
- `SH_aLRT`, `UFBoot` = the two values on the branch above that node. `meets_high_confidence` = `yes` | `no` (SH-aLRT >= 80 AND UFBoot >= 95) | `not_applicable_terminal_branch` (group of one leaf) | `not_applicable_whole_tree` | `no_support_value`. This is the support of the branch above the group. The node whose call cut the group off differs by root: `cut_above_group_over_roots` (`<call> at <node> (<SH-aLRT/UFBoot>) x<roots>`).
- `stable_under_roots` / `roots_with_group` / `n_roots_with_group` of `n_roots_run`: no root is picked. `group_stability` = the stability state at the primary level (as in `B4_copies`).
- `substitution_model` from the IQ-TREE report `<tree prefix>.iqtree` (beside the tree file, in `--model-reports-dir`, or in `..\stage2\<prefix>\`), only when the tree file beside that report has the md5 of the tree read; else `not_recorded` (`model_source` says what was looked for). Checked on the delivered trees: 17 of 17 staged subsets (for example TRIM_S07: JTT+F+G4, ModelFinder by BIC); `b4_trees` 28 of 33, `b4_trees_13taxa` 17 of 21, `b4_trees_T2` 0 of 1 without the argument, and 33 / 21 / 1 (all) with `--model-reports-dir D:\_WL_tree_rebuild_TRIM_CTL_2026-11-29\galaxy_runs`. Rows on the 17 staged subsets: 25 (N12 21, N0 4); high confidence yes 11, no 6, group of one leaf 6, whole tree 2; node = anchor under every root 17, whole tree 2, anchor differs between roots 6; `consistency` ok 25.
**Figure lane (L22): the table is in the folder its finder already takes** (`fc10\data.py::assignment_runs` globs `<run>\B4_copies_<fam>.tsv`), but `load_assignments` does not read it yet. The change in `fc10\data.py::load_assignments` (lines 122 and 149-150; not edited by this lane): after `sup = _support(folder, fam)` add `fp = os.path.join(folder, f"B4_group_provenance_{fam}.tsv"); prov = {(r.subset_id, str(r.level), str(r.group)): r for r in read_tsv(fp).itertuples()} if os.path.exists(fp) else {}`; then `group_root_node_id = prov[(r.subset_id, lev, g)].gene_tree_node_id` and `node_cut_support = f"SH-aLRT {p.SH_aLRT} / UFBoot {p.UFBoot} ({p.meets_high_confidence})"` when the key is in `prov` (keep the present text otherwise).

## G6. Tests and regression
- `python -B -W error -m unittest tests.test_long_alignment -v`: 9 tests OK, 0.2 s (9 s with start-up): the four fixtures of the request (POS- 80,822-bp alignment over two members and a fragment; POS- 50-kb alignment over one copy plus intergenic sequence; NEG- 25-kb alignment of one long gene; NEG- 40-kb LiftOn / BRAKER3 models untouched, `merge_split_ambiguous` unchanged), the rule off reproducing the earlier behaviour, strict comparison (30,000 kept, 30,001 excluded), sweep 20 / 30 / 50 kb = 3 / 2 / 1 excluded rows on the fixture, input order, synthetic package fixture unchanged.
- `python -B -W error -m unittest tests.test_group_provenance -v`: 7 tests OK, 5 s (10 s with start-up): rows = groups of the per-copy table at every level (same ids, same copies, one row each); node leaf set, label and both supports recomputed from the Newick text alone; planted groups (30/40 -> no; 93/100 -> yes); a group of one leaf gets no support value; nothing stored; model read only from the report of the same tree.
- Whole suite `python -B -W error -m unittest discover -s tests`: **243 tests OK in 148 s** (158 s with start-up; 225 before + 9 + 7 + 2 in `test_family_cuts`). `python -B gfc_graph.py`: SELF-TEST PASSED.
- Regression (script `D:\_tmp_hog_requests_2026-12-01\regress_1201.py`; expected folders `B4fix_<subset>`; one subset measured first: 26 s; all 17 with 4 jobs: 103-105 s per mode; tables `regression_1201_<mode>_per_subset.tsv`, `regression_1201_ruleon_columns.tsv` there). Rule off: 17 of 17 subsets, 10 of 10 tables byte-identical, run info equal. Rule on (the code as it runs): 8 tables byte-identical in 17 of 17; `B4_end_to_end`: TRIM 852 -> 861 rows, columns that differ on the shared rows: `rank_on_chromosome` 257, `flags` 76, `excluded_interval` 12, `locus_class` 14; CTL 1,791 -> 1,850 rows (1 row gone: a BRAKER3-only copy whose only candidate record is now a long row), `rank_on_chromosome` 1,172, `flags` 366, `excluded_interval` 31, `locus_class` 33, and `start` / `end` / `evidence_sources` / `n_sources` on 1 row; `tree_state`, `group`, `group_state`, `group_stability`, `group_N0`, `membership_state` identical on every shared row. `B4_figure_leaves`: `rank_on_chromosome` on 1-6 leaves in 8 subsets. Folders: `RESULTS\rebuilt_trees_TRIM_CTL_2026-11-29\TEST_req1201_ruleon_<subset>` (17; the prefix `TEST_` keeps them out of the figure lane's run of record); the 17 rule-off folders were moved to `D:\_WL_GFC_SD_closure_2026-11-29_data\L08_requests_1201_regression_ruleoff\`.

## G7. Left open
1. DECISION (author): a spliced alignment longer than 30 kb that agrees with a gene model. As coded it becomes its own excluded row and the gene's copy only loses that source: on the four hatching chromosomes 503 annotated copies lose `miniprot` as a source (no GFC089 copy leaves a view) and 44 copies change coordinates (their span no longer includes the long alignment). Genome-wide 8,995 of 47,103 (Gar) and 9,465 of 46,667 (Mac) raw miniprot alignments exceed 30 kb, so a production build will hold thousands of such rows. Alternative: keep it as evidence of the gene when it lies inside the model's span. Item I065 words this as "a flag, not a blind filter".
2. DECISION (author): 34 long rows of the pilot families had membership state `supported` (TRIM 5, CTL 29; WL06 H1 rows with an intact reading frame among them). They are excluded by the rule; list: flag `long_spliced_alignment` in `B4_end_to_end_<FAM>.tsv` of any `TEST_req1201_ruleon_*` folder.
3. A chain of alignment fragments (each <= 30 kb, gaps <= 20 kb) can span more than 30 kb as one locus: the rule looks at each record alone and does not touch it.
4. Texts written for a long row still begin "excluded assembly interval" / state `excluded_interval` (existing columns, not reworded); the rule is named after it.
5. B5 (`b5_og_network_subsets.py`) and B2 result tables on disk (`tree_inputs_TRIM_CTL_2026-11-29`) are from before the rule; the tree inputs do not change, the catalogue counts in those tables do.
6. `group_provenance` runs the root ensemble of the base configuration once more. Its cost was not timed apart on the real trees (synthetic tree: 0.4 s beside 0.7 s for `process_tree`); the 17 subsets ran in 11-46 s each with 4 jobs.
7. The figure lane's finder takes the newest folder that is not a test folder: today that is `L14_13taxa_2026-11-30` (CTL only, earlier code). Not touched by this lane.

## G8. Work-control entries (plain lines; not applied: `apply_receipts.py` and `build_work_control.py` were not run; no new item id was created)
item_id: HOG.FC03.I065
status: TESTED
code_ref: code\gfcgraph\copies.py::build_copies; code\gfcgraph\copies.py::is_long_spliced_alignment; code\gfcgraph\settings.py::long_spliced_alignment_max_span_bp
test_ref: code\tests\test_long_alignment.py::TestLongSplicedAlignment
result_ref: F:\data\_WL_GFC_SD_closure_2026-11-29\L08_copy_catalogue_hog_graph\RESULTS\long_alignment_rule_GFC089_2026-12-01\LONG_ALIGNMENT_before_after_copies_GFC089_2026-12-01.tsv
evidence_kind: real_bounded
limitation: chromosome cut of one label (GFC089) and the two pilot-family cuts, unfrozen catalogue; a long alignment that agrees with a gene model becomes its own excluded row (author decision open); chains of fragments are not covered

item_id: HOG.FC03.I093
status: TESTED
code_ref: code\gfcgraph\b4.py::group_provenance; code\validation\b4_rebuilt_trees.py::run_family; code\validation\b4_rebuilt_trees.py::find_model
test_ref: code\tests\test_group_provenance.py::TestGroupProvenance
result_ref: F:\data\_WL_GFC_SD_closure_2026-11-29\L08_copy_catalogue_hog_graph\RESULTS\rebuilt_trees_TRIM_CTL_2026-11-29\TEST_req1201_ruleon_TRIM_S07\B4_group_provenance_TRIM.tsv
evidence_kind: real_bounded
limitation: written on the 17 staged subset trees in test folders; the run of record with this table is for the tree lane (L14); the three L14 folders of 2026-11-30 were written with the earlier code

proposed_item: group provenance table B4_group_provenance_<FAM>.tsv, one row per stored group x level with the defining gene-tree node, SH-aLRT and UFBoot of the branch above it, the high-confidence test, the roots, the substitution model and the tree file with md5 (file 19 section 4 fields group root / node ID and node / cut support; related items HOG.TREE.I081, HOG.TREE.I078)
proposed_item_status: TESTED
proposed_item_code_ref: code\gfcgraph\b4.py::group_provenance
proposed_item_test_ref: code\tests\test_group_provenance.py::TestGroupProvenance
proposed_item_result_ref: D:\_tmp_hog_requests_2026-12-01\regression_1201_ruleon_per_subset.tsv
proposed_item_evidence_kind: real_bounded
proposed_item_note: not registered; to be given an id by the coordinator; the figure lane L22 still has to read the table (change named in G5)

proposed_item: regression of 1 Dec on the 17 staged subsets, existing B4 tables against B4fix_<subset>: rule off 10 of 10 tables byte-identical in 17 of 17; rule on 8 of 10 byte-identical, B4_end_to_end and B4_figure_leaves differ by the long alignment rule, groups identical
proposed_item_status: TESTED
proposed_item_code_ref: D:\_tmp_hog_requests_2026-12-01\regress_1201.py
proposed_item_test_ref: D:\_tmp_hog_requests_2026-12-01\regression_1201_ruleoff_per_subset.tsv
proposed_item_result_ref: D:\_tmp_hog_requests_2026-12-01\regression_1201_ruleon_columns.tsv
proposed_item_evidence_kind: real_bounded
proposed_item_note: not registered; decision items for the author are G7 points 1 and 2
