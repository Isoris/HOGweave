"""Writes RESULTS/OUTPUT_LAYOUT_SPEC_HOGweave_<date>.md and RESULTS/REPO_PROPOSAL_HOGweave_outputs_<date>.md.
The column lists come from hogweave_export/schema.py and sources.OUTPUT_RULES, so the documents cannot drift from the code.
  python -B -X utf8 make_spec_docs.py"""
import os, sys
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE); sys.dont_write_bytecode = True
from hogweave_export import schema as S, sources as SRC, VERSION
from hogweave_export.orgsd import SD_COLS, SD_DEF

DATE = "2026-12-02"          # date of the validation tables and of the pin manifest
DOC_DATE = "2026-12-03"          # date of the two documents
RES = os.path.join(os.path.dirname(HERE), "RESULTS")

TREE = """HOGweave_out/<run_id>/
  README_FIRST.txt            what to open first, the words, the rules
  run_info.json               tool versions, inputs with md5, rules (500-kb cluster rule and minimum 3, support rule, level of the tree groups, masks), the plan of outputs
  summary_statistics.txt      counts per layer for the run and per family unit, T = M + U + D + R totals, the CHECKS
  CHECKS.tsv                  self-validation: one row per check (expected, observed, pass / FAIL)
  MANIFEST.tsv                every file: path, bytes, sha256, unit type, unit id, source file and its md5
  tables/                     whole-run tables, tab-separated, one row = one thing, stable ids, each with <table>.README.txt
     copies.tsv  clusters.tsv  components.tsv  cluster_edges.tsv  families.tsv  tree_groups.tsv  tree_group_membership.tsv
     group_presence_absence.tsv / .Rtab   group_copy_number.Rtab   group_presence_absence.rows.tsv   (the Roary-style table + the kind of every row)
     orthogroups.tsv  orthogroup_membership.tsv  orthogroup_x_haplotype_counts.tsv  orthogroup_x_species_counts.tsv  species_annotation_sources.tsv  hog_levels.tsv
     genespace_positional_pairs.tsv  copy_annotation.tsv
     organisation_per_cluster.tsv  organisation_gene_path.tsv  organisation_modules.tsv  organisation_homologous_comparison.tsv  organisation_cluster_crosswalk.tsv  cluster_x_sd.tsv
     hogweave_features.all.gff3  hogweave_features.<haplotype>.gff3  hogweave_clusters.bed  clusters.bed  copies.bed
     figures_index.tsv  outputs_not_produced.tsv
  sequences/                  all_copies.protein.faa  all_copies.cds.fna  all_copies.NO_SEQUENCE.tsv  clusters.regions.fna  README.txt
  annotation/                 <haplotype>.hogweave.gff3   (the annotation of record + HOGweave attributes on member genes; gene-grouped order of the release)
                              <haplotype>.hogweave.sorted.gff3   (coordinate-sorted copy: bgzip -k <file> ; tabix -p gff <file>.gz)
  figures/                    organisation_overview_all_families.pdf
  docs/                       DEFINITIONS_gene_organisation.md (draft)
  families/<family_id>_<name>/
     family_card.md           what exists for this family, in words
     cluster_cards_<family>.pdf    all cluster cards of the family, one page each
     all_members.protein.faa  all_members.cds.fna
     trees/                   (family units) tree PDF, pages/*.png, page index, tip table, tree_files/ (.treefile, .contree, input FASTA, leaf map),
                              alignments/ (the stored alignment and trimmed alignment of every subset tree job, as stored), TREES_MANIFEST.tsv
     matrices/                (family units) cluster x tree group, cluster x orthogroup, occupancy, layer figures + their crosswalk tables
     network/                 network figure (family units) + cluster_edges.tsv of the family
     groups/                  (family units) <tree group>.faa: members + nearest sequences of other species, marked OUTGROUP
     components/<component_id>/
        component_card.tsv  component_card.md
        locus_map_<page>.png / .pdf  + _VALUES_SHOWN.tsv     (the page that shows the matched clusters)
        clusters/<cluster_id>/
           cluster_card.png        THE PER-CLUSTER FIGURE
           cluster_card.tsv        its row of clusters.tsv, one field per line
           copies.tsv              its copies in genomic order
           tree_tips.tsv           rows of the tree tip table for its copies (with page numbers)
           tree_excerpt.nwk        the stored subset tree(s) pruned to its copies + nearest sequences of other species
           organisation.tsv        its organisation path (gfcarch)
           members.protein.faa  members.cds.fna  members.genomic_loci.fna  members.NO_SEQUENCE.tsv
           cluster_region.fna  (or cluster_region.COORDINATES.txt with a samtools faidx line)
           cluster.gff3  members.bed  cluster.bed  cluster_annotation.tsv
  annotation_release/         THE GENE-CLUSTER ANNOTATION LAYER (run of record only): a compact, self-standing folder for deposit
     <assembly>.geneclusters.clusters.{all,Gar,Mac}.gff3.gz + .bed     gene_cluster features with cluster_member children
     <assembly>.geneclusters.annotations.tsv.gz      one row per cluster: the complete characterisation + confidence flags
     <assembly>.geneclusters.members.tsv.gz          one row per copy x cluster;  .copies_outside_clusters.tsv.gz
     <assembly>.geneclusters.organisation.tsv.gz     gene path with module and boundary flags;  .organisation_modules.tsv.gz
     <assembly>.geneclusters.relationships.tsv.gz    cluster-cluster: counterpart, shared groups, SD pairs;  .sd_links.bedpe (provisional)
     <assembly>.OG_HOG.relationships.tsv.gz (+ .parquet when pyarrow is installed)   <assembly>.OG.species_counts.tsv.gz
     <assembly>.geneclusters.{treegroups,orthogroups}_x_haplotype.presence_absence.tsv.gz + .Rtab
     <assembly>.geneclusters.family_library.faa.gz   <assembly>.geneclusters.trees.tar.gz
     README_annotation_release.md  DATA_DICTIONARY.tsv  COVERAGE_of_the_annotation_layer.tsv  OUTPUTS_NOT_PRODUCED.tsv  MANIFEST.tsv  CITATION_and_LICENCE.txt
  check_runs_not_of_record/<run_id>/     the same layout for runs that are not of record; never mixed into the tables above
  orthogroup_clusters_all/               'OrthoFinder in, clusters out' (command from-orthofinder; check-run level)
     tables/orthogroup_clusters.tsv  orthogroup_presence_absence.tsv / .Rtab  COMPARISON_with_record.tsv   summary_statistics.txt
"""

EXTRA = [
    ("orthogroups.tsv", "one row per orthogroup of the OrthoFinder run that holds a copy of the run", "orthogroup; families_of_the_run; n_genes_total; n_<species> (one per species); <species> (gene ids as in OrthoFinder's Orthogroups.tsv, 'none' when empty)"),
    ("orthogroup_membership.tsv", "long form: one row per gene of an orthogroup", "orthogroup; species; haplotype; orthofinder_id; transcript_id; gene_id; copy_id"),
    ("orthogroup_x_species_counts.tsv", "annotated genes per species per orthogroup (CAFE input table)", "orthogroup; count_<species> x 17; catalogue_labels; family_unit; counts_note. Annotation source per species: species_annotation_sources.tsv"),
    ("hog_levels.tsv", "which grouping layers the run stores and which is the tree group of record", "layer; source; role; stored_in"),
    ("genespace_positional_pairs.tsv", "one-to-one gene pairs between the haplotypes (counterpart windows)", "Orthogroup; gar_id; mac_id; transcripts; id_global; positions and strands of both genes; pair_strand_relation; rbh; gs_hit; gs_anchor; gs_block; gs_same_og"),
    ("copy_annotation.tsv (and cluster_annotation.tsv per cluster)", "one row per copy: functional annotation", "copy_id; gene_id; haplotype; feature_type; product; gene_description; gene_biotype; dbxref; gene_model_source; transcript_id; release_protein_id; identical_to_release_protein (yes / no / not compared: reason; the sequence written is the exporter's translation); n_transcripts; n_exons; cds_length_bp; protein_length_aa; internal_stop_codons; cds_length_multiple_of_3; protein_identity_to_reference; dna_identity_to_reference; model_label (LiftOn label: synonymous, frameshift, ...); liftover_status; partial; ipr__* (every column of the gene-level InterProScan table)"),
    ("organisation_cluster_crosswalk.tsv", "one row per (cluster of the export, cluster of the organisation run)", "cluster_id; source_cluster_id; family_id; chromosome; start; end; counted_once; organisation_cluster_id; relation (catalogue clusters: exact, joined by id; unit clusters: their own organisation row + one row per label cluster of ANY label that overlaps them: exact span / label cluster inside the unit cluster / unit cluster inside the label cluster / partial overlap / none); organisation_start; organisation_end; shared_bp; shared_copies; label_among_the_unit_labels; in_flag_table; organisation_source"),
    ("organisation_per_cluster.tsv", "one row per cluster: internal organisation (gfcarch) or the reason why it is not computed", "cluster_id; source_cluster_id; family_id; organisation (computed / not_computed); organisation_reason; n_members; n_other_genes_in_span; median_distance_between_members_bp; spacing_structure; cooriented_fraction; strand_runs; n_intervening_genes; n_sequence_classes (classes of members with a protein); n_members_without_sequence_class; n_classes_counting_each_member_without_protein_as_its_own (the count stored by gfcarch); signed_class_path (nc = member without a sequence class); periodic_module_statement; n_modules_called; modules; n_subarrays; pattern_flags; flags_set_n; in_shape_model; te_bp_share_of_spacers; sd_org__* (columns of the SD output set when given; those joined to the organisation run of the label clusters are not applicable to a unit cluster); l104__* (unit clusters)"),
    ("organisation_gene_path.tsv (and organisation.tsv per cluster)", "one row per unit of a cluster path", "cluster_id; source_cluster_id; family_id; haplotype; chrom; order; unit_kind; gene_id; copy_id; label_path (sequence class, or nc); signed_token; start; end; strand_chrom; strand_rel; gap_to_prev_bp; copy_category; biotype; other_family_id; flags"),
    ("organisation_modules.tsv", "one row per repeated block of a class path", "cluster_id; source_cluster_id; module_id; kind; called; call_wording (candidate module (nominal P; BH q) / tested, not called); reason; unit; unit_genes; n_repeats; members_in_module; n_members; coverage; first_member_rank; last_member_rank (members counted from 1); first_member_order_gfcarch_0based; last_member_order_gfcarch_0based; order_p; module_P_nominal; module_q_BH; boundary_uncertainty"),
    ("cluster_members.tsv", "one copy in one cluster that lists it, in genomic order", "cluster_id; rank_in_cluster; copy_id; primary_cluster_of_the_copy; member_start; member_end (interval of the member in the source of this cluster call, inside the cluster); same_interval_as_the_copy_record"),
    ("organisation_homologous_comparison.tsv", "one row per matched cluster pair: organisation of one against the other", "pair_id; cluster_a; cluster_b; correspondence_class; correspondence_support; state; n_a; n_b; d_signed; d_unsigned; part_copy_number; part_class_turnover; part_reordering; part_orientation; orientation_used; class_jaccard; retained_copies; retained_share_of_smaller; module_homology; correspondence_state; counterpart_class_of_cluster_a (the rows 'not compared: counterpart not placed' keep the words of lane L104)"),
    ("cluster_x_sd.tsv", "one row per cluster: SD overlay (provisional, SD pairs not frozen)", "cluster_id; family_id; chromosome; start; end; " + "; ".join(SD_COLS) + "; sd_source; sd_state. " + SD_DEF + ". Read from the join tables of the SD output set (lane L95), keyed by cluster_id; the own interval overlap and a second recount are checks"),
    ("outputs_not_produced.tsv", "one row per output that could not be made", "output; unit; missing_input; note"),
    ("MANIFEST.tsv", "one row per file of the output", "path; bytes; sha256; unit_type; unit_id; source_file; source_md5"),
    ("CHECKS.tsv", "one row per check", "check; expected; observed; result (pass / FAIL); note"),
    ("hogweave_features.*.gff3", "HOGweave's own features for a genome browser (GFF3 3.2.1, sorted, parents before children)", "types: gene_cluster (ID = cluster id; family, counts, component, partner clusters, counterpart state, organisation, run id, run kind); cluster_member (Parent = cluster; copy id, gene id, orthogroup, tree_group, group_kind, counted, annotated, discovery route, state, clustered yes / no; copies not in a cluster are top-level); counterpart_window (placed counterpart region of a cluster without a matched cluster, with the number of one-to-one pairs); counterpart_note (every other cluster without a partner in its component: counterpart not placed, or shown on the locus map without a pair); masked_region; segmental_duplication (one feature per end of an SD pair: pair_id, pair_end, orientation, identity_pct, ends_overlap_each_other; provisional, SD pairs not frozen). The files are coordinate-sorted and bgzip-ready"),
    ("hogweave_clusters.bed", "BED12 track of the clusters; blocks = member copies, overlapping or nested copies merged into one block; itemRgb by family", "standard BED12"),
    ("group_presence_absence.rows.tsv", "one row per row of the presence / absence tables, plus the tree groups that are not rows (no copy in a cluster)", "row_id; family_id; group; row_kind; residual_group (yes / no); in_the_table; copies_in_clusters"),
    ("families/<unit>/trees/TREES_MANIFEST.tsv", "one row per subset tree of the unit", "subset_tree; state; tree_file; files_exported; alignment (stored alignment: sequences, leaves, same sequence set yes / no); alignment_files; model; leaves_in_tree; roots_run; groups_root_stable; copies_in_groups; groups_residual; copies_in_residual_groups; gfcgraph_version"),
]

ROARY = [("gene_presence_absence.csv", "tables/group_presence_absence.tsv", "rows: tree groups (family units) or orthogroups (other classes) instead of genes; columns: one per CLUSTER instead of one per isolate; cells: copy ids"),
         ("gene_presence_absence.Rtab", "tables/group_presence_absence.Rtab", "0 / 1"),
         ("(no Roary file)", "tables/group_copy_number.Rtab", "copies per group per cluster"),
         ("summary_statistics.txt", "summary_statistics.txt", "counts per layer; core / shell classes are replaced by M / U / D / R position classes per component"),
         ("clustered_proteins", "tables/tree_group_membership.tsv, tables/orthogroup_membership.tsv", "long form: group, member"),
         ("number_of_genes_in_pan_genome.Rtab, number_of_conserved_genes.Rtab, number_of_new_genes.Rtab, number_of_unique_genes.Rtab", "tables/components.tsv (T, M, U, D, R per component and haplotype), tables/orthogroup_x_haplotype_counts.tsv", "two haplotypes, not many isolates: no accumulation curves; the decomposition T = M + U + D + R takes their place"),
         ("pan_genome_reference.fa", "sequences/all_copies.protein.faa, sequences/all_copies.cds.fna, families/<family>/groups/<group>.faa", "one record per copy, not one representative per group"),
         ("accessory_binary_genes.fa.newick, core_gene_alignment.aln", "families/<family>/trees/ (subset trees of record, tip tables, tree pages), clusters/<cluster>/tree_excerpt.nwk", "gene trees per family, not an isolate tree"),
         ("accessory.tab, core_accessory.tab, *.header.embl", "tables/hogweave_features.*.gff3, hogweave_clusters.bed, annotation/<haplotype>.hogweave.gff3", "browser tracks"),
         ("blast_identity_frequency.Rtab", "(none)", "not applicable"),
         ("(no Roary file)", "tables/clusters.tsv, components.tsv, cluster_edges.tsv, families.tsv, copies.tsv", "physical clusters, their matched sets and the network of clusters: what HOGweave adds"),
         ]

def _flow_states():
    """state per stage, read from RESULTS/VALIDATION_orchestrator_stages_<date>.tsv when it exists (written by hand-off of the validation runs)"""
    f = os.path.join(RES, f"VALIDATION_orchestrator_stages_{DATE}.tsv"); d = {}
    if os.path.exists(f):
        for l in open(f, encoding="utf-8"):
            p = l.rstrip("\n").split("\t")
            if len(p) >= 2 and p[0].isdigit():
                d[int(p[0])] = p[1]
    return d


_ST = _flow_states()
_s = lambda n, default: _ST.get(n, default)
FLOW = f"""| stage | what | run by | executed from `run` (state on {DATE}) |
|---|---|---|---|
| 1 | read the OrthoFinder result (Orthogroups.tsv; species tree, N0.tsv and gene trees when present) | hogweave_export from-orthofinder | {_s(1, 'executed (record inputs, tiny fixture)')} |
| 2 | family / orthogroup universe: a family definition file (`<FAM>.family.json` in the pinned code); `--family-from-orthogroups OGxxxx,OGyyyy` writes a minimal definition note (the label's own orthogroups) | gfcgraph family definition + l13_extend.py | {_s(2, 'never executed from `run`')} |
| 3 | candidate table and physical clusters by the distance rule (500 kb from the running maximum end, >= 3 members; both are parameters) | gfcgraph validation steps | {_s(3, 'never executed from `run`')} |
| 4 | positional correspondence between the genomes (GENESPACE-on-orthogroups pairs, or a supplied pairs table) | existing tables | input stage, no command |
| 5 | alignments + trees per subset (IQ-TREE, one tree at a time, memory gate; `run-local` repeated until `validate` reports no job left, at most 40 rounds) | l14_20_stage2.py | {_s(5, 'never executed from `run`')} |
| 6 | tree groups and residual groups | gfcgraph b4_rebuilt_trees.py (family as a parameter from 0.7.2; the record is 0.7.1; the pin is 0.7.3) | {_s(6, 'never executed from `run`')} |
| 7 | cluster x group matrices, components, T = M + U + D + R | hogweave run_hogweave.py | {_s(7, 'never executed from `run`')} |
| 8 | figures per family and component (locus maps: fc10; tree pages: L88) | lane scripts | {_s(8, 'never executed from `run`: manual (environment variables of lane L90)')} |
| 9 | export + CHECKS; cluster cards | hogweave_export export | {_s(9, 'executed (run of record, check runs, tiny fixture)')} |

Stages 2-7 run as subprocesses of the lane scripts from a lane-local pinned copy of the code (`make_pin.py`: copy of lane L90's 0.7.3 copy, manifest `RESULTS\\MANIFEST_pin_gfc073_L93_{DATE}.tsv`); the 0.7.5 code line is not pinned. Validation tables: `RESULTS\\VALIDATION_a_regression_stages6to9_{DATE}.tsv`, `RESULTS\\VALIDATION_b_cystatin_end_to_end_{DATE}.tsv`.
"""

ENTRY = """| entry point | minimum inputs | what comes out |
|---|---|---|
| 1 | OrthoFinder result + one GFF3 per genome | clusters of every orthogroup (or family label), orthogroup tables, feature GFF3 / BED |
| 2 | the same + genome FASTA (protein / CDS are cut from GFF3 + genome) | adds sequences per cluster / family / run, cluster regions, cluster.gff3, the annotated full GFF3; locus maps when the renderer ran |
| 3 | the same + gene trees, or the tree stage | adds tree groups, residual groups, cluster x group matrices, components, T = M + U + D + R, tree excerpts |
| 4 | an existing HOGweave run directory (gfcgraph B4 tables + hogweave tables) | export only: this is how the run of record is exported today |
"""


SD_IN_CLUSTERS = ("sd_pairs_with_an_end_in_cluster", "sd_pairs_both_ends_overlap_span", "sd_pairs_contained_in_span", "sd_pairs_contained_in_span_separate_ends", "sd_pairs_both_ends_hold_a_member_copy", "sd_pairs_one_end_in_cluster", "sd_share_of_span", "sd_organisation_class_PROPOSAL", "sd_source", "sd_state")


def cols_md():
    out = []
    for name, (desc, cols) in S.T.items():
        out += [f"### tables/{name}", "", desc, "", "| column | definition |", "|---|---|"]
        out += [f"| `{c}` | {d} |" for c, d in cols]
        if name == "clusters.tsv":
            out += ["", "Columns added when the SD layer is given:", "", "| column | definition |", "|---|---|"] + [f"| `{c}` | {d} |" for c, d in S.EXTRA_COLS.items() if c in SD_IN_CLUSTERS]
        out.append("")
    out += ["### Further tables and files", "", "| file | one row = | columns |", "|---|---|---|"]
    out += [f"| `{a}` | {b} | {c} |" for a, b, c in EXTRA]
    return "\n".join(out)


def io_md():
    L = ["| output | needs (inputs) | when the input is missing |", "|---|---|---|"]
    for o, n, note in SRC.OUTPUT_RULES:
        L.append(f"| {o} | {'; '.join(n)} | a row in tables/outputs_not_produced.tsv{('; ' + note) if note else ''} |")
    L.append("| organisation tables, organisation.tsv, organisation strip on the cards (catalogue-label clusters) | organisation tables of gfcarch (run on the label clusters) | organisation = not_computed with the reason |")
    L.append("| the same for the clusters of the family units | `--organisation-units <folder>`: the gfcarch tables of the unit clusters keyed by source cluster id (lane L104) | organisation = not_computed for the unit clusters, with the overlapping label clusters named |")
    L.append("| cluster_x_sd.tsv, SD columns of clusters.tsv, SD arcs on the card, segmental_duplication features | `--sd-intervals`: sd_pairs.tsv of the SD output set (lane L95; its join tables beside it are read by cluster id), or sd_features.all.gff3, or a BED | SECOND SOURCE: the intra-cluster SD pairs stored by the organisation run, labelled so; otherwise 'not assessed' |")
    L.append("| organisation_per_cluster.tsv: columns sd_org__* | `--sd-organisation`: sd_organisation_per_cluster.tsv of the SD output set | a row in outputs_not_produced.tsv |")
    L.append("| families/<unit>/trees/alignments/ | stored alignments of the subset tree jobs (tree_work_dir) | a row per subset tree without a stored alignment |")
    L.append("| copy_annotation: release_protein_id, identical_to_release_protein | release protein FASTA per genome | 'release protein file not given' |")
    return "\n".join(L)


INTERFACE = """## Interface (for other output sets, e.g. the SD output set of lane L95)

- **Sequence names**: as in the assembly FASTA of record (`C_gar_LG01` ... / `C_mac_LG01` ...). The two haplotypes have different sequence names, so one GFF3 / BED can hold both.
- **Haplotype labels**: `Gar` = *C. gariepinus* haplotype, `Mac` = *C. macrocephalus* haplotype of the F1 assembly. Never father / mother.
- **Coordinates**: 1-based, closed in every table and in GFF3; 0-based, half-open in BED (column names `start0`, `end` in BED-like tables with a header).
- **Stable ids**: `cluster_id` = `<family>-G<nn>` / `<family>-M<nn>` (numbered along haplotype, chromosome, start; the ids printed on the locus maps); `source_cluster_id` keeps the id of the source table. `copy_id` = `<haplotype>:<gene id>` for annotated genes, the catalogue's id for loci without a gene model. `component_id` = `<family>-K<nn>`. `family_id` = unit id (TRIM, CTL) or catalogue label (GFC001 ...). Ids do not change between exports of one run.
- **Tables**: tab-separated, UTF-8, LF; comment lines start with `# ` (tool version, run id and kind, haplotype and coordinate convention, one sentence saying what a row is); one header line; no empty cell where a state is meant (a missing layer is written in words). `yes` / `no` for booleans.
- **GFF3**: version 3.2.1, `##sequence-region` lines from the genome index, percent-encoding of reserved characters in column 9, sorted by sequence and start, parents before children; source column `HOGweave`.
- **MANIFEST.tsv**: `path` (relative, forward slashes), `bytes`, `sha256`, `unit_type` (run / family / component / cluster), `unit_id`, `source_file`, `source_md5`.
- **Join keys offered to other sets**: `cluster_id` (tables/clusters.tsv, clusters.bed), `copy_id` (tables/copies.tsv, copies.bed), `tables/organisation_cluster_crosswalk.tsv` for the organisation run.
- **Read from other sets** (optional): `--sd-intervals` (sd_features.all.gff3 with a `pair_id` attribute, or sd_pairs.tsv with chrom / start / end of both copies, or a BED), `--sd-organisation` (sd_organisation_per_cluster.tsv keyed by `cluster_id`: its columns are merged with the prefix `sd_org__`). Everything SD is labelled "provisional, SD pairs not frozen"; wording "overlaps a segmental duplication" only.
"""


def spec():
    return f"""# HOGweave standard output: layout specification

Lane L93 of WL12, {DOC_DATE}. Tool: `{VERSION}` (lane code `L93_hogweave_output_layout\\code\\hogweave_export`). DRAFT of the design for the author; the export of the run of record follows it.

## Answer to "one folder per network or per cluster?"

**Figures and cards live per component, with one subfolder per cluster.** A component is a matched set of clusters across the two haplotypes: it is what one locus-map page shows. A cluster without a matched partner is a component of one. The network of clusters is a **table** (`tables/cluster_edges.tsv`: edges with their class) and one figure per family; it is not a folder level. Hierarchy: **run / family / component / cluster**.

In the spirit of Roary, a small set of fixed, documented, whole-run tables is what every user opens first (`tables/`), and the per-unit folders carry the figures and the data behind each unit.

## One rule: outputs follow inputs

Each output declares the inputs it needs. The exporter produces everything the given inputs allow; for each output it cannot make it writes a row in `tables/outputs_not_produced.tsv` with the missing input. Never a silent gap, never a failure. `--dry-run` prints, for the inputs it found, which outputs will and will not be produced.

{io_md()}

## Complete of the complete

Every family, component, cluster and copy has a row; every cluster has a folder. Masked LG15 records, copies that are not counted and copies without a gene model are present with their state. Where a layer does not exist the state says so in words: "no tree group of record for this class", "counterpart not placed", "no tree: tree input without a delivered tree", "not assessed: ...", "not_computed: ...". The only table where an empty cell is a value is `group_presence_absence.tsv` (empty = no copy of the group in that cluster of the same family, as in Roary).

## Two cluster sets, kept apart (improvement on the first proposal, from the data)

The record holds two cluster calls, and both are exported, told apart by `cluster_set`:

1. **Clusters of the catalogue labels** (cluster table `clusters_bp_gap_500kb_v1.0.2`: 500-kb rule, three or more annotated member genes of one label). 652 rows; 586 are counted once (312 Gar / 274 Mac, in 135 labels); 66 rows are a second family label of a physical locus already counted: they are listed with `counted_once = no` and the reason, they have a folder and a card, and they enter no count.
2. **Clusters of a family unit with tree groups** (hogweave view `inclusive_gap500kb_min3` on the unit's counted copies, recovered copies without a gene model included): TRIM 38, C-type lectin 43.

So the TRIM family appears as the unit `TRIM` (38 clusters, tree groups, T = M + U + D + R) and as its three labels GFC007 / GFC008 / GFC009 (label clusters; their copies carry the tree groups of the unit). A copy has one primary cluster (`cluster_id`: unit cluster, else a counted-once label cluster, else the second-label cluster that is the only one listing it: 8 copies, column `primary_cluster_counted_once`) and the list of every cluster that names it (`all_cluster_ids`).

**Counts are not all additive.** `families.tsv` counts a copy in every family row that lists it: its column sums (10,795 copies, 7,126 in clusters) are not the run totals (8,732 and 5,278). "Counted once" is the definition of the source cluster table (lane L24 / gfcarch: one representative per set of label clusters declared the same physical locus); it counts clusters once, not copies: 243 copies sit in counted-once clusters of two labels. Other rules give other numbers {{definition}}: clusters with the same member-gene set as another label cluster: 23 (not 66); loci after merging every overlapping label-cluster span: 251 Gar / 238 Mac (not 312 / 274). `summary_statistics.txt` and `README_FIRST.txt` of every export print these numbers from the data.

**Presence / absence rows.** Rows are groups with at least one copy in a cluster (TRIM 85 of 99 tree groups, C-type lectin 82 of 90); the other tree groups are listed in `group_presence_absence.rows.tsv`, which also carries `row_kind` and `residual_group` for the .Rtab files.

**Coordinates of a member inside a cluster.** A gene_cluster feature has the coordinates of `clusters.tsv`, and every cluster_member lies inside its cluster: a member is written with the interval it has in the source of that cluster call (`tables/cluster_members.tsv`: member_start, member_end). For 95 member rows this differs from the copy record of `copies.tsv`, because a family unit holds a merged record of the same gene that reaches further (attribute `copy_record_interval`).

**Organisation layer.** Read from the gfcarch runs, never recomputed: label clusters from lane L21, clusters of the family units from lane L104 (`--organisation-units`, joined by source cluster id; columns `l104__*` and the module wording come from that lane's export-layout tables). Sequence class: complete-linkage class of the member proteins (local alignment Smith-Waterman, BLOSUM62, gap 11 / 1; identity >= 0.7 with coverage of the longer protein >= 0.5); the pool is the organisation run (label clusters) or the family unit over both haplotypes (unit clusters), so the class letters of the two runs are not the same letters and another pool gives other classes; `nc` = member without a sequence class. A called module is a "candidate module (nominal P; BH q)", never a supported repeat unit; otherwise "tested, not called". Member positions are printed from 1 (the gfcarch tables count from 0).

**Sequences.** The protein and CDS written are the exporter's own cut and translation (GFF3 + genome of record); `copy_annotation.tsv` gives the release protein id and whether the two are identical. Copies inside a masked interval of assembly v1.0.2 get no sequence record and a reason in NO_SEQUENCE.tsv.

## The tree

```text
{TREE}```

## The per-cluster figure (cluster card)

One compact page per cluster, drawn from the exported tables only (no new analysis): title (cluster id, family, haplotype, position, partner); a to-scale track with one tick per copy (masked intervals hatched); the copies in genomic order as strand arrows, coloured and numbered by tree group (or orthogroup where there is no tree group), residual groups outlined in black, a mark under each copy for counted / gene model; a to-scale line with the SD pairs whose two ends overlap the span as brown arcs (solid = contained in the span, dashed = an end reaches beyond it and is clipped; o = the two ends overlap each other, i = inverted; every arc has its own height, so the number drawn is the number stated); the organisation strip (genes of the span in order: member gene = sand box carrying the letters of its sequence class, grey box = member without a sequence class, hollow box = other gene; sub-array boundaries, modules; no colour of the group palette is used) or the reason why it is not computed; the composition bar (the cluster's row of the cluster x group matrix) with a key (number, colour, id, kind, copies); a text block (coordinates, copies, groups, component and counterpart, organisation, tree pages, locus map); red footer "DRAFT, not placed". Colours: a fixed 8-slot order, never cycled; the 9th and later groups are grey and keep their number; colours are shared by the clusters of one component. One PNG (2,000 px wide) per cluster and one multi-page PDF per family.

## The flow and its entry points

The run is a pipeline with named stages; the user gives an OrthoFinder results directory, one GFF3 + genome FASTA (+ protein FASTA) per genome, an optional family-label table and optional masks.

{FLOW}
{ENTRY}
Commands: `python -m hogweave_export` (export, entry point 4), `python -m hogweave_export from-orthofinder` (entry points 1 / 2: clusters of every orthogroup, `--group-by orthogroup | family-label`), `python -m hogweave_export run` (the orchestrator: `--dry-run`, `--from-stage`, `--to-stage`, state file `flow_state.json`, `--all-labels` for the plan of every family label). A new run is labelled "check run, not of record" unless its id is the record's.

{INTERFACE}
## Tables: columns

{cols_md()}

## Check runs

Runs that are not of record (NLR on gfcgraph 0.7.5; myoglobin-like and cystatin-like on the 0.7.3 lane copy of lane L90) are exported only under `check_runs_not_of_record/<run_id>/` with the same layout; none of their rows enters the tables of the record.

## Open design questions for the author

See the hand-back of lane L93 (same date).
"""


def repo():
    ex = os.path.join(os.path.dirname(HERE), "tests", "example_output_tiny")
    NEX = sum(len(fs) for _, _, fs in os.walk(ex))
    roary = "\n".join(["| Roary file | HOGweave file | difference |", "|---|---|---|"] + [f"| {a} | {b} | {c} |" for a, b, c in ROARY])
    return f"""# Proposal: how the HOGweave repository presents its outputs

Lane L93, {DOC_DATE}. For the coordinator's next sync; nothing was written into `F:\\data\\HOGweave`.

## What to add to the repository

1. `docs/OUTPUTS.md`: the text below, ready to copy.
2. The package `hogweave_export` (lane `L93_hogweave_output_layout\\code\\`), through the sync table of `tools/sync_from_lanes.py` (new row: L93 -> `lanes/L93_hogweave_output_layout/code/`; include `hogweave_export/`, `make_spec_docs.py`; EXCLUDE `hogweave_export_paths.json` or commit it as `hogweave_export_paths.example.json`: it holds absolute paths of the author's disks).
3. The tiny synthetic fixture and its example output, so that the repository shows the layout without unpublished data: `tests/make_fixture.py`, `tests/test_export.py`, `tests/test_fix_rules.py`, `tests/fixture_tiny/` (2 toy families, 3 clusters, two 60-kb random sequences; about 150 kB) and `tests/example_output_tiny/` (the export of the fixture: {NEX} files, about 1 MB; made by `HOGWEAVE_KEEP_EXAMPLE=1 python -m unittest test_export test_fix_rules`). Everything in it is synthetic.
4. NOT in the repository: any file of `HOGweave_out/` of the runs on the project data (sequences, GFF3, tables, figures of the unpublished assemblies), and the pinned code copy on D:. They stay on D:.
5. One line in `README.md` under Layout: "`docs/OUTPUTS.md`: the standard output of a run (tables, folders per family / component / cluster, figures per cluster)", and in Components a row for `hogweave_export`.

## The annotation release as the final output of the tool

`python -m hogweave_export` ends, for the run of record, with `annotation_release/`: the gene-cluster annotation layer as a resource in its own right (clusters with coordinates, member genes, orientation, internal organisation, copy number, orthogroup and tree-group composition, SD links, cross-haplotype correspondence, confidence flags), with a data dictionary, a manifest and a coverage table that says what the layer holds and what it does not. `python -m hogweave_export release` rebuilds it from a finished export. Formats follow the object: clusters as GFF3 / BED / TSV, relationships as TSV (Parquet when pyarrow is installed), SD links as BEDPE, proteins as FASTA, trees as Newick. Check runs are never released.

## Deposit layout in four categories: where each HOGweave output goes

| category | HOGweave content | source in the export |
|---|---|---|
| 01 Genomes and annotations (ready-to-use resources, reference libraries, integrated tracks) | the gene-cluster annotation layer | `annotation_release/` (all files); for a browser also `annotation/<haplotype>.hogweave.sorted.gff3` (the gene annotation with HOGweave attributes) |
| 02 Complete analyses | the full export of the run of record; the check runs, marked; the lane folders with receipts and verifier reports | `HOGweave_out/<run>/` (tables/, families/, sequences/, figures/, orthogroup_clusters_all/), `check_runs_not_of_record/`, the WL12 lanes named in run_info.json |
| 03 Publication data | source tables of the figures and tables placed in the manuscript | `tables/figures_index.tsv` names every figure file and its source; the `_VALUES_SHOWN` tables beside the locus maps; `tables/group_presence_absence.*`, `components.tsv` |
| 04 Documentation (data dictionaries, manifests, methods, dependencies, reproducibility) | layout specification, definitions, data dictionary, manifests, versions and input hashes | `docs/OUTPUTS.md` (this proposal), `annotation_release/DATA_DICTIONARY.tsv` + README, `tables/*.README.txt`, `docs/DEFINITIONS_gene_organisation.md` (draft), `MANIFEST.tsv`, `run_info.json`, `CHECKS.tsv`, the pin manifest |

## docs/OUTPUTS.md (ready to copy)

# The output of a HOGweave run

HOGweave writes one output tree per run. A small set of whole-run tables is what you open first; folders per family, component and cluster hold the figures and the data behind each unit. Hierarchy: run / family / component / cluster. A component is a matched set of clusters across the genomes compared (what one locus-map page shows); the network of clusters is a table, not a folder.

Rule: **outputs follow inputs.** Every output declares the inputs it needs; what cannot be made is listed in `tables/outputs_not_produced.tsv` with the missing input.

### Quick start

```text
python -m hogweave_export --dry-run            # which inputs were found, which outputs will be made
python -m hogweave_export                      # export the default run of the paths file
python -m hogweave_export --family TRIM        # one family only (whole-run tables stay complete)
python -m hogweave_export from-orthofinder     # OrthoFinder Orthogroups.tsv + GFF3 -> clusters of every orthogroup
python -m hogweave_export run --dry-run        # the whole flow, stage by stage, with the commands
then open:  <out>/<run>/README_FIRST.txt, summary_statistics.txt,
            tables/clusters.tsv, tables/copies.tsv, tables/group_presence_absence.tsv,
            families/<family>/cluster_cards_<family>.pdf,
            tables/hogweave_features.all.gff3 in a genome browser
```

No argument is required: inputs are named in one paths file (`hogweave_export_paths.json`, `--paths` to use another), globs take the newest match, and the tool prints what it picked.

### Layout

```text
{TREE}```

### Inputs and outputs

{io_md()}

### Entry points and stages

{ENTRY}
{FLOW}
### Roary correspondence

{roary}

### Tables

{cols_md()}

{INTERFACE}
### Words

Tree group = group at the ancestor of the genomes compared, read from a reconciled gene tree. Residual group = a group that may hold more than one ancestral gene. Counterpart (column `counterpart_class`, one of three, the same in the confidence flags, the component state, the GFF3 and the card): counterpart_cluster (same component, or a cluster of the family in the placed region of the locus map although the pair table holds no pair) / counterpart_region_placed_no_cluster_of_the_family (not evidence of absence) / counterpart_not_placed. None of them says that a cluster is missing. Counted = the copy enters the counts of the run (the reason is in `counted_why`). All figures of an export are drafts until placed.
"""


if __name__ == "__main__":
    os.makedirs(RES, exist_ok=True)
    for name, txt in ((f"OUTPUT_LAYOUT_SPEC_HOGweave_{DOC_DATE}.md", spec()), (f"REPO_PROPOSAL_HOGweave_outputs_{DOC_DATE}.md", repo())):
        with open(os.path.join(RES, name), "w", encoding="utf-8", newline="\n") as fh:
            fh.write(txt)
        print("written", os.path.join(RES, name), len(txt))
