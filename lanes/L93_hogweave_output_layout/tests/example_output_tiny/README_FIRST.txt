HOGweave output · run TOY_RUN (check run, not of record)
============================================================

THIS IS A CHECK RUN, NOT OF RECORD. Nothing here is a result of record.
Open first:
  summary_statistics.txt        counts per layer, for the run and per family unit, and the CHECKS
  tables/clusters.tsv           one row per cluster (ids, position, copies, groups, partner, organisation, figures)
  tables/copies.tsv             one row per copy (every copy of the run, counted or not, with its state in words)
  tables/group_presence_absence.tsv   the Roary-style table: tree groups / orthogroups x clusters, copy ids in the cells
  tables/families.tsv           one row per family: what exists for it
  tables/hogweave_features.all.gff3 + hogweave_clusters.bed   load into a genome browser (IGV / JBrowse)

Layout (run / family / component / cluster):
  run_info.json, MANIFEST.tsv, CHECKS.tsv, summary_statistics.txt
  tables/        whole-run tables, tab-separated, one row = one thing, each with a .README.txt (columns defined)
  sequences/     all_copies.protein.faa, all_copies.cds.fna, clusters.regions.fna
  annotation_release/   the gene-cluster annotation layer as a self-standing folder (run of record only): GFF3 / BED / TSV, data dictionary, manifest; README_annotation_release.md
  annotation/    <haplotype>.hogweave.gff3 = the annotation of record with HOGweave attributes on member genes
  figures/       whole-run figures (organisation overview)
  docs/          definitions
  families/<family>/   family_card.md, cluster_cards_<family>.pdf, trees/, matrices/, network/, groups/ (family units), all_members.*
      components/<component>/   component_card.tsv + .md, locus_map_<page>.png / .pdf + _VALUES_SHOWN.tsv
          clusters/<cluster>/   cluster_card.png, cluster_card.tsv, copies.tsv, tree_tips.tsv, tree_excerpt.nwk, organisation.tsv,
                                members.protein.faa, members.cds.fna, members.genomic_loci.fna, members.NO_SEQUENCE.tsv, cluster_region.fna,
                                cluster.gff3, members.bed, cluster.bed, cluster_annotation.tsv
  check_runs_not_of_record/<run>/   the same layout for runs that are not of record (never mixed into the tables above)
  orthogroup_clusters_all/   'OrthoFinder in, clusters out': clusters of every orthogroup by the distance rule (check-run level)

Words: tree group = group at the ancestor of the two haplotypes read from a reconciled gene tree; residual group = a group that may hold more than one ancestral gene;
haplotypes = the C. gariepinus (Gar) and C. macrocephalus (Mac) haplotypes of the F1 assembly; column counterpart_class has three values: counterpart_cluster / counterpart_region_placed_no_cluster_of_the_family / counterpart_not_placed (counts below); none of them says that a cluster is missing.
A component = a matched set of clusters across the two haplotypes (what one locus-map page shows). The network of clusters is a table (tables/cluster_edges.tsv), not a folder level.
Two cluster sets are kept apart (column cluster_set): the clusters of the catalogue labels (the 500-kb rule on annotated member genes; counted once per physical locus) and the clusters of a family unit with tree groups (same rule on the unit's counted copies, recovered copies included).
Rule of the output: OUTPUTS FOLLOW INPUTS. Every output that could not be made is a row of tables/outputs_not_produced.tsv with the missing input.
Coordinates: 1-based closed in tables and GFF3; 0-based half-open in BED. All figures: DRAFT, not placed.

Counterpart state of the 3 clusters: counterpart_cluster 2 (same component 2; shown in the placed region of the locus map, no pair in the cluster pair table, components not joined 0); counterpart_region_placed_no_cluster_of_the_family 0; counterpart_not_placed 1.

SD columns (provisional, SD pairs not frozen): definitions: with_an_end_in_cluster = at least one end overlaps the span (>= 1 bp) = one_end_in_cluster + both_ends_overlap_span; both_ends_overlap_span = both ends overlap the span, an end may reach beyond it; contained_in_span = both ends lie completely inside the span (the column 'both ends inside' of the SD output set); both_ends_hold_a_member_copy = separate ends (they do not overlap each other) and each end overlaps >= 1 bp of a member interval of the cluster. A count of 0 in one column does not say that the cluster has no SD: read with_an_end_in_cluster and the class.

Counts are not all additive:
  tables/families.tsv counts a copy in EVERY family row that lists it (a gene with two family labels; a unit and its labels): the column sums are 12 copies and 9 copies in clusters, against 12 and 9 in the run. Run totals: this file and tables/copies.tsv (one row per copy).
  'Counted once' is the definition of the cluster table of the catalogue labels (lane L24 / gfcarch: one physical-locus representative per set of label clusters that the source table declares the same locus): 2 Gar / 1 Mac clusters, 0 second labels. It counts CLUSTERS once, not copies: 0 copies sit in counted-once clusters of two labels.
  Other rules give other numbers {definition}: clusters with the same member-gene set as another label cluster: 0 (instead of 0 second labels); loci after merging every overlapping label-cluster span: 2 Gar / 1 Mac (instead of 2 / 1).
  Primary cluster of a copy: unit cluster, else a counted-once label cluster, else the second-label cluster that is the only one listing it (0 copies; copies.tsv column primary_cluster_counted_once).

Genome browser: tables/hogweave_features.*.gff3 are coordinate-sorted (bgzip -k <file> ; tabix -p gff <file>.gz). annotation/<haplotype>.hogweave.gff3 keeps the gene-grouped order of the annotation release; annotation/<haplotype>.hogweave.sorted.gff3 is its coordinate-sorted copy for bgzip + tabix.
Sequences: copies inside a masked interval of the assembly have no sequence record (reason in NO_SEQUENCE.tsv). Optional layers read from other output sets: organisation (gfcarch, lanes L21 and L104) and segmental duplications (SD output set of lane L95; provisional, SD pairs not frozen).

Size note: cluster regions (flank 10000 bp each side, clipped at the chromosome ends) project to 0 MB per copy of the set (per-cluster files + sequences/clusters.regions.fna = 0 MB); limit 5.0 GB: cluster_region.fna is written for every cluster.
