"""Column definitions of every whole-run table (one source for the writers, the .README files and the layout specification)."""

T = {}
T["copies.tsv"] = ("One row per copy (a physical gene copy on one haplotype of the F1 assembly: an annotated gene, or a candidate locus without a gene model). Every copy of the run is here, counted or not.", [
    ("copy_id", "stable id: <haplotype>:<gene id> for annotated genes, the catalogue's own id for candidate loci"),
    ("gene_id", "gene id of the annotation of record; words when the copy has no gene model"),
    ("haplotype", "Gar = C. gariepinus haplotype, Mac = C. macrocephalus haplotype of the F1 assembly"),
    ("chromosome", "sequence name in the assembly"), ("start", "1-based start"), ("end", "1-based end, closed"), ("strand", "+ / - / . (not recorded)"),
    ("family_unit", "family unit with tree groups that holds this copy (TRIM, CTL), or words"),
    ("family_labels", "catalogue family labels of the gene (GFC ids, '; ' between them) or words when it carries none"),
    ("orthogroup", "orthogroup of the 17-species OrthoFinder run, or 'no orthogroup'"),
    ("tree_group", "tree group at the ancestor of the two haplotypes (id as stored), or 'none: <reason in words>'"),
    ("group_kind", "tree group / residual group (may hold more than one ancestral gene) / single copy at this level / none: <reason>"),
    ("subset_tree", "subset tree that holds the copy as a leaf, or words"),
    ("cluster_id", "primary cluster of the copy (short id). Rule, in this order: (1) the cluster of its family unit if it has one; (2) else the catalogue-label cluster COUNTED ONCE with the smallest id; (3) else the cluster that lists it even though that cluster is a second family label of a locus and is not counted (column primary_cluster_counted_once = no); 'not in a cluster' otherwise"),
    ("primary_cluster_counted_once", "yes / no: is the primary cluster a cluster that enters the cluster counts; 'not in a cluster' otherwise"),
    ("all_cluster_ids", "every cluster that lists the copy ('; ' between them); a gene with two family labels can sit in clusters of both labels"),
    ("component_id", "component of the primary cluster, or 'not in a cluster'"),
    ("counted", "yes / no / not assessed: does the copy enter the counts of the run"), ("counted_why", "the reason, in words"),
    ("annotated", "yes = annotated protein-coding gene model; no (<class of the record>) otherwise"),
    ("has_gene_model", "yes / no: a gene id of the annotation of record exists for the copy"),
    ("discovery_route", "how the copy was found (evidence sources of the catalogue)"),
    ("assignment_state", "state of the tree-group assignment, in words"),
    ("position_class", "M / U / D / R class of the copy in the hogweave view (with its meaning), or 'not assessed: ...'"),
    ("mask_state", "'no', or the masked interval of the assembly that holds the copy (LG15 intervals of v1.0.2)"),
    ("source_table", "table of the run the row was read from")])
T["tree_groups.tsv"] = ("One row per tree group of a family unit (group at the ancestor of the two haplotypes, read from the reconciled subset tree; layer 'N12' of the record).", [
    ("tree_group", "group id as stored"), ("family_id", "family unit"), ("subset_tree", "subset tree of the group"),
    ("kind", "tree group / residual group (may hold more than one ancestral gene) / single copy at this level"),
    ("copies_Gar", "copies on the C. gariepinus haplotype"), ("copies_Mac", "copies on the C. macrocephalus haplotype"), ("copies_total", "all copies of the group"),
    ("copies_in_clusters", "of them inside a cluster"), ("n_clusters", "clusters that hold a copy of the group"), ("clusters", "their ids"),
    ("support_SH_aLRT", "SH-aLRT of the branch above the group (tip table of the tree figures), or words"), ("support_UFBoot", "UFBoot of that branch, or words"),
    ("group_flags", "flags of the record (low support inside, unresolved node inside, residual under which root scope)"),
    ("stability", "stability of the group over the stored root set"), ("group_N0", "group at the root level N0 stored for the copy set, or words"),
    ("tree_pages", "pages of the family tree PDF that show its copies, or words")])
T["tree_group_membership.tsv"] = ("Long form: one row per copy in a tree group.", [
    ("tree_group", "group id"), ("kind", "kind of the group"), ("family_id", "family unit"), ("copy_id", "copy"), ("haplotype", "Gar / Mac"), ("subset_tree", "subset tree"),
    ("support_SH_aLRT", "support of the branch above the group, or words"), ("support_UFBoot", "same"), ("cluster_id", "primary cluster of the copy or 'not in a cluster'")])
T["clusters.tsv"] = ("One row per cluster (three or more members within 500 kb on one chromosome of one haplotype). Two cluster sets are kept apart by the column cluster_set.", [
    ("cluster_id", "short stable id, the one printed on the locus maps (<family>-G<nn> on the C. gariepinus haplotype, -M<nn> on the C. macrocephalus haplotype)"),
    ("source_cluster_id", "id of the cluster in the source table"), ("cluster_set", "which cluster call: clusters of a family unit (hogweave view) or the cluster table of the catalogue labels"),
    ("family_id", "family"), ("family_name", "family name"), ("haplotype", "Gar / Mac"), ("chromosome", "sequence"), ("start", "1-based start"), ("end", "end"), ("span_bp", "end - start + 1"),
    ("counted_once", "yes / no: the cluster enters the cluster counts of the run"), ("counted_once_why", "the reason in words (a second family label of one physical locus is listed, not counted)"),
    ("n_copies", "copies listed in the cluster"), ("n_copies_counted", "of them counted"), ("n_copies_annotated", "of them with an annotated protein-coding gene model"),
    ("n_orthogroups", "orthogroups among the copies"), ("n_tree_groups", "tree groups among the copies (all kinds), or words when the class has none"),
    ("n_residual_groups", "residual groups among them, or words"), ("n_copies_in_residual_groups", "copies in residual groups, or words"), ("n_copies_without_tree_group", "copies without a tree group, or words"),
    ("component_id", "component that holds the cluster"), ("partner_clusters", "clusters of the other haplotype in the same component, or 'none' (read counterpart_class: a counterpart can be shown on the locus map without a pair)"),
    ("counterpart_class", "one of three: counterpart_cluster (a cluster of the family on the other haplotype: same component, or shown in the placed region of the locus map although the cluster pair table holds no pair; then partner_clusters = none) / counterpart_region_placed_no_cluster_of_the_family (not evidence of absence) / counterpart_not_placed"),
    ("counterpart_state", "the same in words, with the evidence (component, locus-map page, number of one-to-one pairs, state of the hogweave view)"),
    ("LG15_mask", "'no' or the masked interval that overlaps the cluster"),
    ("organisation", "internal organisation (gfcarch): flags that are set, or 'not_computed: <reason>'"),
    ("catalogue_cluster_ids_overlapping", "catalogue clusters named by the hogweave node (unit clusters), or words"),
    ("locus_map_pages", "locus-map pages that show the cluster, or 'locus map not rendered'"), ("tree_pages", "tree pages that hold its copies, or words"),
    ("figures", "which figures exist in its folder"), ("folder", "path of the cluster folder inside the output")])
T["components.tsv"] = ("One row per component = a matched set of clusters across the two haplotypes (what one locus-map page shows); a cluster without a matched partner is a component of one. For a family unit one more row holds the counted copies outside clusters, so that the columns add up to the family totals.", [
    ("component_id", "<family>-K<nn>; K00_outside_clusters = counted copies of the unit outside every cluster"), ("family_id", "family"), ("clusters", "clusters in it"), ("n_clusters_Gar", "clusters on the C. gariepinus haplotype"),
    ("n_clusters_Mac", "clusters on the C. macrocephalus haplotype"), ("haplotypes", "haplotypes present"), ("state", "matched / one cluster; counterpart not placed / ..."),
    ("source_component_id", "component id of the hogweave tables, or words"),
    ("Gar_T", "counted copies of the C. gariepinus haplotype in the component (all counted copies = stage 'recovered' of hogweave); 'not assessed' for classes without a hogweave run"),
    ("Gar_M", "of Gar_T, copies of class M: in a cluster with a matched cluster on the other haplotype"), ("Gar_U", "of Gar_T, copies of class U: in a cluster without a matched cluster"), ("Gar_D", "of Gar_T, copies of class D: dispersed, not in a cluster"), ("Gar_R", "of Gar_T, copies of class R: relocated, or in a cluster whose only relation goes to a locus below the minimum"), ("Mac_T", "counted copies of the C. macrocephalus haplotype in the component (stage recovered); 'not assessed' for classes without a hogweave run"), ("Mac_M", "of Mac_T, copies of class M: in a cluster with a matched cluster on the other haplotype"), ("Mac_U", "of Mac_T, copies of class U: in a cluster without a matched cluster"), ("Mac_D", "of Mac_T, copies of class D: dispersed, not in a cluster"), ("Mac_R", "of Mac_T, copies of class R: relocated, or in a cluster whose only relation goes to a locus below the minimum"),
    ("Gar_T_annotated", "counted copies of the C. gariepinus haplotype in the component, annotated gene models only (stage 'annotated')"), ("Gar_M_annotated", "of Gar_T_annotated, copies of class M: in a cluster with a matched cluster on the other haplotype"), ("Gar_U_annotated", "of Gar_T_annotated, copies of class U: in a cluster without a matched cluster"), ("Gar_D_annotated", "of Gar_T_annotated, copies of class D: dispersed, not in a cluster"), ("Gar_R_annotated", "of Gar_T_annotated, copies of class R: relocated, or in a cluster whose only relation goes to a locus below the minimum"),
    ("Mac_T_annotated", "counted copies of the C. macrocephalus haplotype in the component, annotated gene models only"), ("Mac_M_annotated", "of Mac_T_annotated, copies of class M: in a cluster with a matched cluster on the other haplotype"), ("Mac_U_annotated", "of Mac_T_annotated, copies of class U: in a cluster without a matched cluster"), ("Mac_D_annotated", "of Mac_T_annotated, copies of class D: dispersed, not in a cluster"), ("Mac_R_annotated", "of Mac_T_annotated, copies of class R: relocated, or in a cluster whose only relation goes to a locus below the minimum"),
    ("T_equals_M_U_D_R", "yes / no / not assessed"), ("locus_map_pages", "pages that show its clusters, or words"), ("folder", "component folder")])
T["cluster_edges.tsv"] = ("The network of clusters as a table: one row per edge.", [
    ("family_id", "family"), ("cluster_a", "cluster (or 'not a cluster: <locus>' for a dispersed locus of the hogweave network)"), ("cluster_b", "same"),
    ("edge_class", "position / shared orthogroup / shared tree group / position, uncertain (a dispersed locus)"), ("edge_detail", "class detail of the source (e.g. shared residual group only; concordant counterpart)"),
    ("evidence_type", "evidence behind a position edge"), ("support", "support value of the source"), ("orientation", "same / reversed / not recorded"),
    ("n_shared", "groups shared (composition edges)"), ("shared_groups", "their ids"), ("source", "source table / method version"), ("both_ends_clusters", "yes / no")])
T["group_presence_absence.tsv"] = ("The Roary-style table. Rows = groups with at least one copy in a cluster: tree groups for the family units, orthogroups for the catalogue labels (tree groups without a clustered copy are listed in group_presence_absence.rows.tsv); copies of a family unit without a tree group are rows 'no tree group | <orthogroup>' so that every clustered copy is in exactly one row of its family. Annotation columns, then ONE COLUMN PER CLUSTER with the copy ids in the cell (', ' between them). Empty cell = no copy of the group in that cluster of the same family (a count of zero: the only table where an empty cell is a value); 'na' = the cluster belongs to another family.", [
    ("row_id", "<family>|<group or orthogroup>"), ("family_id", "family"), ("group", "tree group id or orthogroup id"), ("row_kind", "tree group / residual group (may hold more than one ancestral gene) / single copy at this level / orthogroup (class without tree groups of record) / orthogroup of copies without a tree group"),
    ("n_clusters", "clusters with at least one copy"), ("n_copies_in_clusters", "copies in clusters"), ("n_copies_Gar", "of them on the C. gariepinus haplotype"), ("n_copies_Mac", "on the C. macrocephalus haplotype"),
    ("<cluster id> ...", "one column per cluster of the run")])
T["orthogroup_x_haplotype_counts.tsv"] = ("One row per orthogroup that holds a copy of the run: copies per haplotype, split by state.", [
    ("orthogroup", "orthogroup id or 'no orthogroup'"), ("family_ids", "families whose copies fall in it"),
    ("Gar_copies", "copies of the run on the C. gariepinus haplotype"), ("Gar_annotated", "of them annotated gene models"), ("Gar_counted", "of them counted"), ("Gar_in_clusters", "of them in a cluster"),
    ("Mac_copies", "copies of the run on the C. macrocephalus haplotype"), ("Mac_annotated", "of Mac_copies, annotated gene models"), ("Mac_counted", "of Mac_copies, counted"), ("Mac_in_clusters", "of Mac_copies, in a cluster"),
    ("Gar_genes_in_OrthoFinder", "genes of the orthogroup in the OrthoFinder table for that haplotype's proteome, or words"), ("Mac_genes_in_OrthoFinder", "genes of the orthogroup in the OrthoFinder table for the proteome of the C. macrocephalus haplotype, or words")])
T["families.tsv"] = ("One row per family: the two family units with tree groups, then every catalogue label. A copy is counted in EVERY family row that lists it (a gene with two labels; a unit and its labels): column sums are not run totals (see summary_statistics.txt).", [
    ("family_id", "id of the family: unit (with tree groups) or catalogue label"), ("family_name", "name of the family"), ("family_kind", "family unit with tree groups / catalogue label / catalogue label (part of a family unit)"), ("unit_of_record", "family unit whose tree groups cover the label, or 'none'"),
    ("clusters_Gar", "clusters listed on the C. gariepinus haplotype"), ("clusters_Mac", "clusters listed on the C. macrocephalus haplotype"), ("clusters_Gar_counted_once", "of clusters_Gar, counted once"), ("clusters_Mac_counted_once", "of clusters_Mac, counted once"), ("components", "components of the family"),
    ("copies", "copies of the family in copies.tsv"), ("copies_counted", "of copies, counted"), ("copies_in_clusters", "of copies, with a primary cluster (of this or another family)"),
    ("tree_layer", "tree of record / check run / none, in words"), ("matrix_figure", "yes / no in words"), ("architecture_entry", "architecture entry of the family in the inventory of lane L88, in words"), ("population_layer", "per-fish layer of the family in the inventory of lane L88, in words"), ("in_text", "place of the family in the manuscript text (inventory of lane L88), in words"), ("missing", "what does not exist for the family (inventory of lane L88)"),
    ("locus_map_pages", "number of locus-map pages exported"), ("cluster_cards", "number of cluster card figures"), ("folder", "folder of the family inside the output")])
T["figures_index.tsv"] = ("One row per figure file in the output tree.", [
    ("unit_type", "run / family / component / cluster"), ("unit_id", "id of the run, family, component or cluster"), ("family_id", "family of the unit"), ("kind", "cluster card / locus map / tree pages / matrix / network / organisation overview / ..."), ("path", "path inside the output"),
    ("source_lane", "lane or package that drew it"), ("source_file", "file it was copied from, or 'drawn by the exporter'"), ("state", "DRAFT, not placed / verified")])

# columns added to clusters.tsv when the SD layer is given (provisional)
_P = " (provisional, SD pairs not frozen)"
EXTRA_COLS = {
    "sd_pairs_with_an_end_in_cluster": "SD pairs with at least one end overlapping the cluster span (>= 1 bp)" + _P,
    "sd_pairs_one_end_in_cluster": "of them, pairs with exactly one end overlapping the span" + _P,
    "sd_pairs_both_ends_overlap_span": "of them, pairs whose two ends both overlap the span (an end may reach beyond it)" + _P,
    "sd_pairs_both_ends_overlap_span_separate_ends": "of the pairs whose two ends overlap the span, those whose ends do not overlap each other" + _P,
    "sd_pairs_contained_in_span": "pairs whose two ends lie completely inside the span ('both ends inside' of the SD output set)" + _P,
    "sd_pairs_contained_in_span_ends_overlap_each_other": "of the contained pairs, those whose two ends overlap each other" + _P,
    "sd_pairs_contained_in_span_separate_ends": "of the contained pairs, those with two separate ends" + _P,
    "sd_pairs_both_ends_hold_a_member_copy": "pairs whose two ends overlap the span, do not overlap each other, and each overlap >= 1 bp of a member interval of the cluster" + _P,
    "sd_bp_in_span": "bp of the span covered by SD ends" + _P,
    "sd_share_of_span": "share of the span covered by SD ends, 0 to 1" + _P,
    "sd_share_of_span_covered_by_intra_cluster_pairs_pct": "bp of the span covered by the ends of contained pairs, percent of the span" + _P,
    "sd_organisation_class_PROPOSAL": "descriptive class of the SD layout at the cluster, first rule that applies: cluster inside one large SD end / SD pairs with both ends inside the same cluster / one end inside, partner in another cluster of the same family / one end inside, partner outside any cluster of the family / SD ends overlap the span beyond its limits only / no SD inside; class names are proposals" + _P,
    "sd_organisation_class_without_self_overlapping_pairs_PROPOSAL": "the same class when pairs whose two ends overlap each other are left out of 'both ends inside'" + _P,
    "sd_source": "source tables of the SD columns", "sd_state": "state of the SD layer",
}
