"""Maturity labels (author rule of 8 Dec 2026; requirement point 9): every step, export and documented feature of HOGweave
carries exactly ONE label.

  [TESTED]                   tests pass AND a known answer (planted fixture or recorded number) or a POS- / NEG- control passes
  [EXPERIMENTAL]             runs; not validated against an independent answer
  [METHOD NOT YET CORRECT]   known or suspected wrong method: a caution note is printed at run time and written in every file

Machine-readable: `maturity` in the provenance line and a `# maturity:` header line of every table written through
contract.write_tsv(maturity=...); one row per file in EXPORT_MANIFEST.tsv; `hogweave maturity` prints the table below.
A label is a statement about the METHOD of a step, not about one run: a table of a check run stays a check run."""
import os
import sys

TESTED, EXPERIMENTAL, NOT_CORRECT = "TESTED", "EXPERIMENTAL", "METHOD NOT YET CORRECT"
LABELS = (TESTED, EXPERIMENTAL, NOT_CORRECT)
COLS = ["tool", "module", "step", "kind", "maturity", "reason", "outputs"]
MANIFEST_COLS = ["file", "rows", "maturity", "maturity_reason", "step"]


def tag(label):
    if label not in LABELS:
        raise ValueError("maturity must be one of %s, not %r" % (LABELS, label))
    return "[%s]" % label


def _r(module, step, kind, maturity, reason, outputs=""):
    tag(maturity)
    return dict(tool="HOGweave", module=module, step=step, kind=kind, maturity=tag(maturity), reason=reason, outputs=outputs)


# ---- the portable layer (hogweave_modules): keys (module, step) are used by the commands at run time
STEPS = [
    _r("igh", "build: segments, loci, counts", "CLI step + export", TESTED,
       "POS-: the IgH numbers of manuscript MS1 are recomputed from the scan tables (V counts, F/ORF/P, spans, J, C; 33 expected values); NEG-: class-label permutation; planted fixture",
       "segments.tsv; loci.tsv; counts.tsv; features.tsv; links.tsv; crosswalk.tsv; feature_annotation.tsv"),
    _r("igh", "build: one-to-one V pairs and order", "CLI step + export", TESTED,
       "alignments run again reproduce the stored pair table (85 of 85 pairs) and the MS1 order statistics; NEG-: order permutation",
       "pairs.tsv; pair_summary.tsv"),
    _r("igh", "build: arrangement of blocks and its comparison between haplotypes", "CLI step + export", EXPERIMENTAL,
       "planted fixture only; no independent answer for the real loci (one assembly per haplotype; J intervals derived, may be 1 bp off)",
       "arrangement.tsv; arrangement_comparison.tsv"),
    _r("igh", "build: per-fish deletion genotypes per segment", "CLI step + export", EXPERIMENTAL,
       "call and segment counts reproduce the recorded numbers (66 / 38 / 10 / 11), but the per-fish value per segment has no independent answer; deletion genotype, not copy number; Gar frame only",
       "values.tsv; segment_measurability.tsv"),
    _r("igh", "D segments", "documented feature", NOT_CORRECT,
       "D segments are not called: the source analysis has no D scan (IgDetective D candidates came from a mammalian signal set and were not interpreted); every D count is 'not assessed'", ""),
    _r("export", "annotate: features, links, feature annotation, interval sets", "CLI step + export", TESTED,
       "planted levels table with hand-written answers (ids, intervals, states, links); partition checks on every run. The label is for the export mechanics: each LEVEL keeps the label of the step that made it",
       "features.tsv; links.tsv; crosswalk.tsv; feature_annotation.tsv; sets/<level>.tsv"),
    _r("export", "annotate: tree-group reading by the root rule (unresolved over loss-minimised groups)", "CLI step + export", EXPERIMENTAL,
       "planted cases pass. A B4 table of gfcgraph 0.7.6 / 0.7.7 holds the author's rule and is read as stored; for a table of 0.7.0 - 0.7.5 (loss-aware scheme) the reading uses the "
       "full root set, a superset of the author's primary set: it can leave a copy unresolved that the author's set would group",
       "feature_annotation.tsv (tree_group_* columns); links.tsv"),
    _r("export", "aggregate: per-fish values up the links", "CLI step + export", TESTED,
       "planted values with hand-written answers (sum over members; a missing member gives NOT_ASSESSED with the reason, never 0)", "values at group levels"),
    _r("export", "map-domains: protein domain -> genomic blocks", "CLI step + export", EXPERIMENTAL,
       "planted gene models on both strands; not checked on real data; correct only when the scanned protein is the protein of the model transcript", "features.tsv (domain rows with blocks)"),
    _r("export", "sets: variant -> feature set files (REGENIE, SAIGE-GENE, PLINK / GCTA)", "CLI step + export", EXPERIMENTAL,
       "planted variants land in the expected sets; the files were not read by REGENIE, SAIGE or PLINK in this lane", "variant_feature.tsv; regenie/; saige/; plink/"),
    _r("export", "reissue-ids: plan of the reissue of candidate copy ids, old ids as crosswalk aliases", "CLI step + export", TESTED,
       "planted table with hand-written answers; on the copy table of the stored run the counts recorded by the integration lane come back (923 candidate ids, 115 differing). "
       "Prepared only: no stored table is rewritten", "copy_id_reissue_plan.tsv; crosswalk_aliases.tsv"),
    _r("export", "source-records: original source records and gene-model interval of every copy, beside copies.tsv", "CLI step + export", EXPERIMENTAL,
       "planted records with hand-written answers pass; on the stored run the rebuild is compared with copies.tsv row by row and the gene models with the annotation GFF3 (CHECKS.tsv). "
       "Not yet verified by a second person or agent", "copy_source_records.tsv; copy_intervals.tsv; models_joining_copies.tsv; rebuilt_not_in_copies.tsv"),
    _r("export", "members: the features below one feature, down the links (screen; members.tsv with --out)", "CLI step", TESTED,
       "planted links with hand-written answers (tests.test_modules: orthogroup, component and IgH family members)", "members.tsv"),
    _r("transcripts", "model: model transcript per gene; copy - transcript crosswalk", "CLI step + export", TESTED,
       "planted cases of each rule step (answers by hand, the cases of the WL71 tests); port of genearch.choose_transcript, whose rule held for 236 of 236 copies in the WL71 verification",
       "model_transcripts.tsv; copy_transcript_crosswalk.tsv"),
    _r("plot", "locusmap: locus map page from tables (tracks, gene boxes, evidence links, outlines, zones, marks, labels, strips, insets, value tracks)", "CLI step (figure)", EXPERIMENTAL,
       "planted tests (link guard refuses identifier / name / symbol links; track geometry; drawn counts); regression redraws of S-R6 and S-R5 (lane WL121) compared by eye and by counts; no independent check yet",
       "<base>.png; <base>.pdf; <base>_VALUES_SHOWN.tsv; <base>_AUDIT.tsv"),
    _r("plot", "familycard: family locus cards packed on pages (true positions, ancestral groups, links, cohort dosage, domains)", "CLI step (figure)", EXPERIMENTAL,
       "port of Extended Data Fig. 8 of MS2B (28 Dec 2026): planted tests and a redraw of the 18 families of that figure compared copy by copy; independent check 28 Dec 2026: counts and tests recounted, faults corrected with one regression test each; the corrected version was not checked a second time",
       "<base>.png; <base>.pdf; <base>_COPIES.tsv; <base>_LINKS.tsv; <base>_AUDIT.tsv"),
    _r("plot", "cardlibrary: one family locus card per family with an index page", "CLI step (figure)", EXPERIMENTAL,
       "planted tests (every copy exactly once in the companion table, parts joined); drawing as familycard; independent check 28 Dec 2026: counts and tests recounted, faults corrected with one regression test each; the corrected version was not checked a second time",
       "index.html; cards/<family>.png; cards/<family>.pdf; CARDS_COPIES.tsv; CARDS_LINKS.tsv; CARDS_AUDIT.tsv"),
    _r("plot", "clusterlayers: many measurements of many gene clusters on one page", "CLI step (figure)", EXPERIMENTAL,
       "port of Extended Data Fig. 2 of MS2B (29 Dec 2026): planted tests (classes at the limits, rank correlations against scipy, ranking, missing never 0); compared with the stored figure tables v3 and v5; independent check 29 Dec 2026, faults corrected, second check 29 Dec 2026: numbers of the real page confirmed again, remaining faults on hard inputs corrected with regression tests",
       "<base>.png; <base>.pdf; <base>_CLASSES.tsv; <base>_CORRELATIONS.tsv; <base>_CLUSTERS.tsv; <base>_AUDIT.tsv"),
    _r("plot", "copydifference: where the copy-number differences of gene families between two genomes lie", "CLI step (figure)", EXPERIMENTAL,
       "port of Fig. 2 of MS2B (29 Dec 2026): planted tests (every derived value by hand, tests against scipy, empty count never 0); compared family by family with the stored figure table; independent check 29 Dec 2026: all numbers of the real page confirmed, faults on hard inputs corrected with regression tests, second check 29 Dec 2026: numbers of the real page confirmed again, remaining faults on hard inputs corrected with regression tests",
       "<base>.png; <base>.pdf; <base>_FAMILIES.tsv; <base>_TESTS.tsv; <base>_AUDIT.tsv"),
    _r("plot", "locuspage: one gene-family locus in two genomes at true scale", "CLI step (figure)", EXPERIMENTAL,
       "port of Fig. 4A of MS2B (29 Dec 2026): planted tests; every copy, group and link compared with the stored companion tables; independent check 29 Dec 2026: all numbers of the real page confirmed, faults on hard inputs corrected with regression tests, second check 29 Dec 2026: numbers of the real page confirmed again, remaining faults on hard inputs corrected with regression tests",
       "<base>.png; <base>.pdf; <base>_COPIES.tsv; <base>_LINKS.tsv; <base>_AUDIT.tsv"),
    _r("plot", "treeprofile: a gene tree with substitutions and cohort variants below its leaves", "CLI step (figure)", EXPERIMENTAL,
       "port of Fig. 8A of MS2B (29 Dec 2026): planted tests; leaves, nodes and variants compared with the stored companion tables; independent check 29 Dec 2026: all numbers of the real page confirmed, faults on hard inputs corrected with regression tests, second check 29 Dec 2026: numbers of the real page confirmed again, remaining faults on hard inputs corrected with regression tests",
       "<base>.png; <base>.pdf; <base>_TIPS.tsv; <base>_NODES.tsv; <base>_VARIANTS.tsv; <base>_WINDOWS.tsv; <base>_AUDIT.tsv"),
    _r("plot", "cardpatterns: tested patterns of the family cards (group and strand neighbours, low copies, kept order, properties of low copies)", "CLI step", EXPERIMENTAL,
       "new method, not a port (28 Dec 2026): planted blocks, alternation and turned order are found, shuffled labels stay quiet; independent check 28 Dec 2026: counts and tests recounted, faults corrected with one regression test each; the corrected version was not checked a second time",
       "PATTERNS_CLUSTERS.tsv; PATTERNS_PAIRS.tsv; PATTERNS_ACROSS.tsv; PATTERNS_FAMILIES.tsv"),
    _r("plot", "cardrecords: the family cards as records for a knowledge store (schema weave.family_card 0.2)", "CLI step + export", EXPERIMENTAL,
       "planted tests (states of copies without a link, missing dosage stays null, refusals); all 444 records of one library recounted by an independent check; schema 0.2 is a proposal and may change", "CARDS.jsonl; HEADER.json"),
    _r("plot", "alluvial: members in genomic order against their tree groups", "CLI step (figure)", EXPERIMENTAL,
       "planted tests (group states, reversal by the Spearman of group positions); regression redraw of S-R3 (lane WL121); the groups drawn keep the label of the table they come from (tree groups of tables made before 8 Dec 2026: [METHOD NOT YET CORRECT])",
       "<base>.png; <base>.pdf; <base>_VALUES_SHOWN.tsv"),
    _r("plot", "arraypath: class paths of tandem arrays, path distance, per-copy metric violins", "CLI step (figure)", EXPERIMENTAL,
       "planted tests; regression redraw of S-R13 part 1 (lane WL121); no independent check yet", "<base>.png; <base>.pdf; <base>_VALUES_SHOWN.tsv"),
    _r("plot", "tiptracks: clade of a stored gene tree with observed tracks at its leaves (tree group, declared set, domain architecture)", "CLI step (figure) + export", EXPERIMENTAL,
       "planted tests (states of leaves without a domain run, displayed clade, refusals) and the leaf counts of one stored figure come back (lane WL135); no independent check yet",
       "<base>.png; <base>.pdf; <base>_LEAF_STATE.tsv; <base>_VALUES_SHOWN.tsv; <base>_AUDIT.tsv"),
    _r("family", "units: check of a declared unit table (unit_id, copy_id, membership_basis)", "CLI step", TESTED,
       "planted rows with hand-written answers (label basis, free text, copy id without haplotype, duplicates refused)", "units_checked.tsv; units_refused.tsv"),
    _r("family", "catalogue: copy catalogue, round 0 from model sources only; round >= 1 with recovered intervals", "CLI step", EXPERIMENTAL,
       "planted GFF3 with hand-written answers (gene, pseudogene record, model transcript, 0-based coordinates); the model choice between two sources (MS02) is not made: "
       "the first declared source is the record and the others are listed; GFF3 parents must come before their children", "catalogue.tsv; not_in_model_source.tsv"),
    _r("family", "import-b4: stored B4 run folder -> unit table, catalogue, level tables (regression reader)", "CLI step", TESTED,
       "TRIM and CTL of the stored run folder of record: 572 and 715 count-eligible copies = copies_counted of the export of record (external known answer); label-seeded",
       "units.tsv; catalogue.tsv; level_orthogroup.tsv; level_hog.tsv"),
    _r("family", "levels: orthogroup, HOG and network column per copy", "CLI step", TESTED,
       "planted tables with hand-written answers; a copy without a group gets a state text. HOGweave does not infer orthology: the groups are those of the tables given", "levels.tsv"),
    _r("family", "clusters: clusters per unit (gap rule), loci (merged spans), components from anchors", "CLI step", TESTED,
       "parity: the 652 label clusters of the table of record come back member by member and span by span from the W33 membership (MS07); the 489 loci come back; "
       "TRIM 38 and CTL 43 unit clusters of the run of record come back; components only with anchors of MS03 (planted test only, [EXPERIMENTAL] for that part)",
       "clusters.tsv; cluster_members.tsv; copies_outside_clusters.tsv; loci.tsv; components.tsv"),
    _r("family", "compare-clusters: parity of a cluster call with a table of record", "CLI step", TESTED, "planted tables with hand-written answers", "cluster_parity.tsv; cluster_parity_summary.tsv"),
    _r("family", "trees: tree groups of every catalogue copy from a given B4 folder, or from a tree folder with a leaf map", "CLI step", EXPERIMENTAL,
       "trees are not built here (MS09); TRIM and CTL tree groups of the stored folder come back per copy; groups of a folder older than gfcgraph 0.7.6 carry the caution of the root rule. Tree-folder entry (core of WL142 MS09): equal to the stored groups of four units, no independent check",
       "tree_groups.tsv; tree_group_levels.tsv; tree_folder_trees.tsv"),
    _r("family", "export: contract tables of a family run folder", "CLI step + export", TESTED,
       "planted run with hand-written feature ids and links", "export/features.tsv; links.tsv; crosswalk.tsv; feature_annotation.tsv"),
    _r("family", "run: the chain from a JSON configuration", "CLI step", EXPERIMENTAL,
       "planted run end to end; TRIM and CTL from the stored run folder (regression); not yet run for a new family from model sources and a name-free unit table (MS05 open)",
       "RUN_RECORD.tsv + the files of every step"),
    _r("family", "subfamilies: subfamily per copy and unit x subfamily x haplotype tables from one source (tree groups, reference tree, declared column)", "CLI step", EXPERIMENTAL,
       "port of lane WL52 s10 layer 1 (lane state verified, V2.1). Planted trees with hand-written answers; parity of the reference-tree rule with the TRIM calls of "
       "the lane (see PORT_LEDGER). The CTL architecture group rule of the lane (keywords over domain names) is not ported: such a group enters as a declared column. "
       "Member hypothesis (product names) not ported (NameWeave)",
       "subfamily_per_copy.tsv; subfamily_table.tsv; subfamily_by_level.tsv; subfamily_stratified.tsv; subfamily_confounder_association.tsv"),
    _r("family", "repertoire: reconciliation of a declared unit with declared copy sets (crosswalk, placement tiers, counts, nesting)", "CLI step", EXPERIMENTAL,
       "port of lane WL54 CTL-01 (lane state verified, V3). Planted sets with hand-written answers; parity with the counts of the lane crosswalk (see PORT_LEDGER). "
       "Reasons of absence come from states, not from labels (the lane named catalogue labels): those reason texts differ by definition",
       "repertoire_crosswalk.tsv; repertoire_counts.tsv; repertoire_nesting.tsv; repertoire_stratified.tsv; repertoire_confounder_association.tsv"),
    _r("family", "dup-ages: speciation-bracketed duplication nodes under a root ensemble, candidate age brackets per locus, organisation profiles and permutation tests", "CLI step", EXPERIMENTAL,
       "port of lane L28 / WL12 (l28_lib.py, l28_run.py; run of record 1 Dec). Planted trees with hand-written brackets; parity of node states and age classes with the "
       "lane node table (see PORT_LEDGER). Dates only as candidate brackets from a declared calibration; the lane's wording of age classes is replaced by declared "
       "split and genome names {definition}",
       "dup_trees_read.tsv; dup_nodes.tsv; dup_locus_ages.tsv; dup_profiles.tsv; dup_tests.tsv; dup_nodes_stratified.tsv; dup_confounder_association.tsv"),
    _r("family", "imbalance: net and gross copy-number imbalance per unit (N, G1-G4), declared variants v10A and v10B side by side", "CLI step", EXPERIMENTAL,
       "port of lane WL62 (family_imbalance.py 0.1.0 + build_family_matrix.py). The lane tests (author example: net 0, G_evo 10, G_spatial 20, G_combined 20) "
       "carried over; parity with FAMILY_IMBALANCE_DECOMPOSITION.tsv (see PORT_LEDGER). Variants v10A / v10B both written, neither chosen (author decision pending)",
       "imbalance_units.tsv; imbalance_variants.tsv; imbalance_cells.tsv; imbalance_recovery.tsv; imbalance_stratified.tsv"),
    _r("family", "rank-clusters: rank-first runs and tandem arrays per unit over a grid of delta_r and minimum sizes, shuffle null, POS recovery, crosswalk", "CLI step", EXPERIMENTAL,
       "port of lane L19 / WL12 (gfcrank 0.1.0; lane: 35 tests, sweep on a pre-freeze copy universe, no rule chosen, AD042 / AD043 open). Planted known-answer tests "
       "(ranks, between-ranks members, arrays, runs per D, POS states, crosswalk classes, null determinism); parity not run (see PORT_LEDGER). No setting chosen",
       "rank_table.tsv; rank_clusters.tsv; rank_members.tsv; rank_gaps.tsv; rank_sweep.tsv; rank_pos_recovery.tsv; rank_crosswalk.tsv; rank_stratified.tsv; rank_confounder_association.tsv"),
    _r("family", "correspondence: positional correspondence of the clusters of two genomes (rule M126, constants as a parameter grid) with C016 / C017 controls", "CLI step", EXPERIMENTAL,
       "port of lane L20 / WL12 (fc05_controls; lane: fixtures, regression against the W32 table of record, not of record). Planted known-answer tests "
       "(concordant, relocated, one-to-many, composition-only, shuffles, plants, grid side by side); parity not run (see PORT_LEDGER)",
       "correspondence_pairs.tsv; correspondence_settings.tsv; correspondence_controls.tsv; correspondence_clusters.tsv; correspondence_stratified.tsv"),
    _r("family", "locus-pairs: corresponding locus windows of two genomes per unit region from the supported one-to-one pairs of the neighbours", "CLI step", EXPERIMENTAL,
       "port of the data layer of lane L22 / WL12 (fc10 0.3.x regions, _partner_window, locus_pairs; lane: 54 fixture tests, no main example chosen). Planted windows "
       "computed by hand (found, not found, reversed); parity not run (see PORT_LEDGER). The page is drawn by plot locusmap",
       "locus_pairs.tsv; locus_pairs_units.tsv; locus_pairs_stratified.tsv"),
    _r("family", "mobile-state: is a family a mobile element annotated as a gene (domains, repeats, gene inside an element)", "CLI step", EXPERIMENTAL,
       "domain and repeat rules ported from the family_spread screen of MS2B (28 Dec 2026), element rule new (29 Dec 2026): planted tests; independent check 29 Dec 2026, faults corrected, second check 29 Dec 2026: numbers of the real page confirmed again, remaining faults on hard inputs corrected with regression tests",
       "MOBILE_FAMILIES.tsv; MOBILE_COPIES.tsv; MOBILE_CONTROLS.tsv"),
    _r("family", "sign-test: sign test of copy-number differences of shared groups between two genomes, with locus, contig-block, flip and leave-one-contig-out versions", "CLI step", EXPERIMENTAL,
       "port of lane L86 / WL12 s1_sign_test_dependence.py (2 Dec; lane reproduced the three printed tests). Exact binomial checked against the three printed P values; "
       "planted copies with hand-computed loci, flips and LOCO; parity on the lane inputs not run (see PORT_LEDGER)", "sign_tests.tsv; sign_test_groups.tsv"),
    _r("family", "arch-classes: sequence classes per unit by complete linkage over a grid of identity / coverage cut-offs, chaining audit", "CLI step", EXPERIMENTAL,
       "port of lane L21 / WL12 gfcarch seqclass.classes (lane: 38 tests, self-test 30 checks, 'not validation, no number of record'). Planted similarity with "
       "a chaining case by hand; scipy linkage replaced by a stdlib agglomeration (ties by copy order); parity not run (see PORT_LEDGER)", "arch_classes.tsv; arch_classes_audit.tsv"),
    _r("family", "arch-compare: architecture distance of declared homologous cluster pairs on signed class paths (copy number, turnover, reordering, orientation)", "CLI step", EXPERIMENTAL,
       "port of lane L21 / WL12 gfcarch homolog.compare_paths (unchanged formulae; numpy removed). Planted paths with hand-computed distances; parity not run (see PORT_LEDGER)",
       "arch_compare.tsv"),
    _r("family", "comembership: share of bootstrap replicate trees in which two copies share a root-stable group per species-tree level, per-copy stability, duplication-node recovery", "CLI step",
       EXPERIMENTAL, "port of lane WL22 C01 (lane computed, POS / NEG controls; group cutting = L08 Rooted.hogs rule re-implemented on the package reconcile). Planted trees with "
       "hand-derived groups; parity not run (see PORT_LEDGER)", "comembership_info.tsv; comembership_pairs.tsv; comembership_per_copy.tsv; comembership_duplication_nodes.tsv; comembership_controls.tsv"),
    _r("family", "tree-figure: one gene tree with duplication / speciation nodes called on the full tree, tree groups as blocks, selected copies drawn", "CLI step (figure)", EXPERIMENTAL,
       "new command (WL142; layout after a slide figure of 18 Dec 2026). Planted trees by hand: known duplications and speciations, a single-copy tree without duplication, tied roots that "
       "change the event, a selection that changes the event; on one stored unit the node counts of the slide figure come back. No independent check",
       "tree_figure.png; tree_figure.pdf; tree_figure_nodes.tsv; tree_figure_values_shown.tsv; tree_figure_blocks.tsv; tree_figure_caption.txt"),
    _r("family", "dup-modes: DupGen_finder-style duplication modes per pair and gene (collinear, tandem, proximal, transposed, dispersed), MCScanX-style collinearity, sweeps, null", "CLI step",
       EXPERIMENTAL, "port of lane WL05 night lane D1 (collinear.py, s04, s04b, s06; lane computed, 'annotation-based = provisional', D3 did not support the Gar excess genome-wide). "
       "Planted genome with one pair of each mode by hand; parity not run (see PORT_LEDGER)", "dup_mode_pairs.tsv; dup_mode_genes.tsv; dup_mode_blocks.tsv; dup_mode_sweep.tsv; dup_mode_null.tsv"),
    _r("comparative", "topo-weights: topology weights of gene trees over 4 or 5 declared groups (complete enumeration, unresolved apart), inside / outside declared regions", "CLI step",
       EXPERIMENTAL, "port of lane WL22 topoweight.py (15 lane tests) and the A01 summary core; Bio.Phylo and numpy removed. Planted trees with hand-counted weights; parity not run "
       "(see PORT_LEDGER)", "topo_weights_per_tree.tsv; topo_weights_summary.tsv; topo_weights_inside_outside.tsv; topo_weights_controls.tsv"),
    _r("comparative", "miniprot-subloci: array-resolution sub-loci, candidate classes (intact / pseudogenic / partial / unresolved), one-to-one record reconciliation, POS / NEG protein controls", "CLI step",
       EXPERIMENTAL, "port of lane WL55 w04_reconcile.py (rules fixed before the lane runs; lane computed, open author question WL55.Q4). Planted GFF with a spanning hit, "
       "hand-derived classes and verdict; parity not run (see PORT_LEDGER)", "miniprot_reconciled_counts.tsv; miniprot_subloci.tsv; miniprot_controls.tsv"),
    _r("comparative", "anchor-loci: locus class of each locus from declared flanking anchor genes (>= n anchors on the same sequence within a window)", "CLI step", EXPERIMENTAL,
       "port of lane WL55 w14_anchor_locus_class.py (rule fixed before the lane read results). Planted anchors: assigned, ambiguous, unassigned, not searched; parity not run",
       "anchor_locus_classes.tsv"),
    _r("comparative", "locus-outcomes: polarised outcome per locus (similar, lineage gain / loss, both, between clades, unresolved) from copy counts of two focal genomes and their sisters", "CLI step",
       EXPERIMENTAL, "port of lane WL06 EVOL v02 C6 outcome rule (lane state unknown, no controls seen). Planted counts covering every outcome by hand, three tolerances; parity COMPUTED by an independent checker: 387 of 387 lane loci equal",
       "locus_outcomes.tsv; locus_outcomes_sweep.tsv"),
    _r("comparative", "cafe-branches: CAFE5 outputs read per family and declared branch (change, branch P, BH q over every family), declared rule over runs", "CLI step", EXPERIMENTAL,
       "port of lane L78 / WL12 a03_read_cafe.py (lane state unknown; WL55 uses the same chain, state computed). Planted CAFE5 folder with hand-computed q values and rule; "
       "parity COMPUTED by an independent checker on run base_t1_17: change and q equal for 16,769 of 16,769 families; other runs not compared", "cafe_models.tsv; cafe_family_branches.tsv; cafe_branch_summary.tsv; cafe_rule.tsv"),
    _r("comparative", "miniprot-loci: counted hits, loci, intact, annotated and new loci per genome x orthogroup from miniprot alignments of declared queries", "CLI step", EXPERIMENTAL,
       "port of lane L78 / WL12 b03_read_miniprot.py (thresholds fixed from the lane controls, B0). Planted GFF with hand-written loci; parity not run (see PORT_LEDGER)",
       "miniprot_counts.tsv; miniprot_loci.tsv"),
    _r("plugin", "module interface, registry, check kinds", "documented feature", TESTED, "unit tests: registration of an external module, a module that does not load, check kinds", ""),
    _r("contract", "ids, coordinates, value states, table form", "documented feature", TESTED,
       "unit tests; names compared with weave-contract 0.1.0 (WeaveSuite) when that module can be imported", ""),
]
# ---- the lane packages (lanes/): labels given by this review from the lane receipts and verifier reports; these steps are not started by hogweave_cli.py
LANE_STEPS = [
    _r("gfcgraph (L08)", "copy catalogue, typed graph, views", "pipeline step", TESTED, "348 lane tests; planted fixtures; T1 regression 28 of 28 tables (lane L64)"),
    _r("gfcgraph (L08)", "B4 tree groups: residual kind, per-copy states, planted cells", "pipeline step", TESTED, "planted cells with known partitions (200 replicates), verifier report of 1 Dec"),
    _r("gfcgraph 0.7.0 - 0.7.5 (L08)", "B4 stored scheme with the loss-aware roots as the primary root set (every B4 table made before 8 Dec 2026, also the stored TRIM16-like / C-type lectin run and the NLR check run)",
       "pipeline step", NOT_CORRECT,
       "the author's rule (29 Nov, confirmed 3 Dec) makes every fewest-duplication root primary and the loss-aware roots a sensitivity; these tables hold the reverse (coordinator decision H19). "
       "Superseded by the rerun of 8 Dec 2026 under gfcgraph 0.7.7; the manuscripts still cite the stored tables until the rerun is taken over"),
    _r("gfcgraph 0.7.7 (L08)", "B4 code: stored scheme under the author's root rule (every fewest-duplication root, ties kept; outgroup, loss-aware and midpoint roots as sensitivity)",
       "pipeline step", TESTED,
       "after the fixes of the root-rule verify of 8 Dec 2026 (outgroup root moved to the sensitivity set; planted cells pinned, also B4-6, B4-7, LIMIT-1; fixture tests run in the repository). "
       "Planted cells (seed 20261130, 20 replicates): no wrong group written stable in any of the 11 cells, also LIMIT-1 (the loss-aware scheme: wrong and stable in 20 of 20); duplications before the "
       "Gar-Mac split: right partition 0.95 / 1.0 / 0.85 (B4-1 / B4-5 / B4-10), 0.70 in B4-6 (BELOW the 0.80 threshold), 0.40 right + 0.55 residual in B4-7; duplications after the split "
       "(B4-2, B4-3, B4-4, B4-8): recovery 0 of 20, where the loss-aware scheme recovered 20 of 20, by design of the author's rule. Control: the earlier scheme run with the same code gives the stored tables back"),
    _r("gfcgraph 0.7.7 (L08)", "rerun tables of TRIM16-like and C-type lectin under the author's rule without the outgroup root (8 Dec 2026, T1 17-taxon trees)", "run tables", EXPERIMENTAL,
       "made after the verify; not yet seen by an independent verifier; T1 trees only; no downstream table is built from them"),
    _r("gfcgraph 0.7.6 (L08)", "rerun tables of TRIM16-like and C-type lectin of 8 Dec 2026 with the outgroup root still in the primary set", "run tables", EXPERIMENTAL,
       "author rule + outgroup root in the primary set; planted cells pinned; verifier 8 Dec: numbers reproduced, outgroup deviation and B4-6 below threshold open. Superseded by the 0.7.7 rerun"),
    _r("hogweave / hogweave_export / figures", "matrices, levels, standard output tree, figures and manuscript numbers built from B4 tables of the loss-aware scheme (all of them on 8 Dec 2026)",
       "downstream outputs", NOT_CORRECT,
       "their tree groups come from the loss-aware root scheme; the record gate of hogweave (universe.record_gate, switch HOGWEAVE_REQUIRE_AUTHOR_SCHEME) will require the author's scheme and "
       "gfcgraph >= 0.7.7 once the rerun is taken over; until they are rebuilt every such output carries this label (run_hogweave writes CAUTION_ROOT_SCHEME.txt)"),
    _r("gfcgraph (L08)", "loss count of the reconciliation", "pipeline step", NOT_CORRECT,
       "an LCA-mapping inference: a copy missing from an annotation counts as a loss; 'not annotated' is not separated from 'not found in the corresponding region'"),
    _r("hogweave 0.1.1 (L35)", "cluster x group matrices, occupancy, typed network, T = M + U + D + R", "pipeline step", TESTED, "66 lane tests; planted selfcheck entered as external known answer; NEG- label shuffles"),
    _r("hogweave 0.1.1 (L35)", "U (counterpart not found) = 0", "documented feature", NOT_CORRECT, "U = 0 follows from missing callable-absence evidence, not from a measurement (stated in every table header)"),
    _r("hogweave 0.2.1 (WL65)", "levels: orthogroup, HOG7, crosswalks, per-copy lookup table", "pipeline step", TESTED, "18 planted tests; four kinds of checks; verifier recomputed the tables"),
    _r("hogweave 0.2.1 (WL65)", "levels: HOG17r (reconstructed 17-species HOG)", "pipeline step", EXPERIMENTAL,
       "rule-based approximation: on the 7-species run the rule puts 2.2 % of the Gar + Mac genes (7.9 % of NLR genes) in another member set than OrthoFinder's own HOG file"),
    _r("hogweave 0.2.1 (WL65)", "levels: sequence-network components", "pipeline step", NOT_CORRECT,
       "the edge floor is a 1 % null, so one giant component is expected: a component is not evidence of a group (verifier finding F6)"),
    _r("hogweave 0.2.1 (WL65)", "levels: network communities (Louvain, 20 seeds)", "pipeline step", EXPERIMENTAL, "seed stability reported; not reproduced by the verifier; parameters are a proposal"),
    _r("hogweave 0.2.1 (WL65)", "follow-up scripts p1 - p6 (NLR LG12)", "analysis scripts", EXPERIMENTAL,
       "19 tests; verifier fixes applied; lane-specific paths; model transcript of p5 uses another rule than hogweave_modules.transcripts (4 NLR records differ)"),
    _r("hogweave_graph (WL58)", "biological object graph (many-to-many, OG x locus native)", "library", EXPERIMENTAL, "4 unit tests; version string 'proposed, not assigned'; not yet fed by a family run"),
    _r("hogweave_export 0.1.1 (L93)", "standard output tree of a run", "pipeline step", TESTED, "106 checks after the fix round of 3 Dec"),
    _r("gfcrank (L19), fc05_controls (L20), gfcarch (L21), fc10 (L22)", "rank-first clusters, correspondence controls, cluster architecture, microsynteny glyphs", "pipeline steps", EXPERIMENTAL,
       "lane tests pass; receipts say 'check run', no rule chosen or 'not validation'"),
    _r("L28 / L18 scripts", "duplication ages; network figures", "analysis scripts", EXPERIMENTAL, "no unit tests"),
]


def lookup(module, step_prefix):
    for r in STEPS:
        if r["module"] == module and r["step"].startswith(step_prefix):
            return r
    raise KeyError("no maturity row for %s / %s" % (module, step_prefix))


def announce(module, step_prefix, log=None):
    """print the label of a CLI step; a caution note on stderr for [METHOD NOT YET CORRECT]. -> (label with brackets, reason)"""
    r = lookup(module, step_prefix)
    (log or print)("maturity %s: %s %s" % (r["maturity"], module, r["step"]))
    if r["maturity"] == tag(NOT_CORRECT):
        caution(module + " " + r["step"], r["reason"])
    return r["maturity"], r["reason"]


def caution(what, reason):
    sys.stderr.write("CAUTION [METHOD NOT YET CORRECT]: %s: %s\n" % (what, reason))
    sys.stderr.flush()


def table(include_lanes=True, external=()):
    return STEPS + (LANE_STEPS if include_lanes else []) + list(external)


class Manifest:
    """collects one row per written file; write() gives EXPORT_MANIFEST.tsv"""
    def __init__(self):
        self.rows = []

    def add(self, path, n, maturity_row, out_dir):
        self.rows.append(dict(file=os.path.relpath(path, out_dir).replace("\\", "/"), rows=n, maturity=maturity_row["maturity"], maturity_reason=maturity_row["reason"],
                              step=maturity_row["module"] + " " + maturity_row["step"]))


class Writer:
    """writes the tables of one output folder: every file gets `maturity` in its provenance line and a `# maturity:` header
    line, and a row in EXPORT_MANIFEST.tsv. steps: {file name: maturity row}; default: the row of files not named."""
    def __init__(self, out_dir, default, steps=None):
        self.out, self.default, self.steps, self.manifest = out_dir, default, steps or {}, Manifest()

    def __call__(self, path, rows, cols, prov=None, comments=()):
        from . import contract as K
        row = self.steps.get(os.path.basename(path), self.default)
        p = dict(prov or {}, maturity=K.MATURITY_TOKENS[row["maturity"]], maturity_reason=row["reason"], maturity_step=row["module"] + " " + row["step"])
        head = ["maturity: %s %s" % (row["maturity"], row["reason"])]
        if row["maturity"] == tag(NOT_CORRECT):
            head.insert(0, "CAUTION [METHOD NOT YET CORRECT]: do not use the numbers of this file as results")
        n = K.write_tsv(path, rows, cols, p, head + list(comments))
        self.manifest.add(path, n, row, self.out)
        return n

    def finish(self, prov=None):
        from . import contract as K
        for lab in sorted({r["maturity"] for r in self.manifest.rows if r["maturity"] == tag(NOT_CORRECT)}):
            caution("files of this output folder", "; ".join(r["file"] for r in self.manifest.rows if r["maturity"] == lab))
        return K.write_tsv(os.path.join(self.out, "EXPORT_MANIFEST.tsv"), self.manifest.rows, MANIFEST_COLS, prov,
                           ["one row per file of this folder with its maturity label (exactly one of [TESTED], [EXPERIMENTAL], [METHOD NOT YET CORRECT])"])
