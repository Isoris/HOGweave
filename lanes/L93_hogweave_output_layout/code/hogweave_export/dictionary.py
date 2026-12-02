"""Units and definitions of the columns that come from other output sets (sd_org__*: SD output set; l104__*: unit-cluster organisation run), and the rule that gives every release column a unit.
A unit is looked up in an explicit table; a name pattern is used only for prefixes that say the unit (n_, count_) or suffixes (_pct)."""
import re

PV = " (provisional, SD pairs not frozen)"
UNIT_ONLY = "; filled for the clusters of the family units only"
NOT_UNIT = "; organisation run of the label clusters only (not applicable to a cluster of a family unit)"

BP = {"start", "end", "start0", "start1", "end1", "start2", "end2", "span_bp", "copy_record_start", "copy_record_end", "median_distance_between_members_bp", "sd_bp_in_span", "gap_to_prev_bp", "l104__boundary_step_bp"}
FRACTION = {"cooriented_fraction", "te_bp_share_of_spacers", "sd_share_of_span", "coverage", "l104__share_members_without_sequence_class", "l104__spacer_c20_containment_median"}
PROB = {"order_p", "module_P_nominal", "module_q_BH", "l104__q_position_null", "l104__q_step_shuffle_null", "l104__module_P_nominal", "l104__module_q_BH"}
RANK = {"rank_in_cluster", "order", "member_rank", "first_member_rank", "last_member_rank", "first_member_order", "last_member_order", "first_member_order_gfcarch_0based", "last_member_order_gfcarch_0based"}
MODEL = {"l104__PC1", "l104__PC2", "l104__PC1_classes_over_members_with_protein", "l104__PC2_classes_over_members_with_protein"}
COUNT = {"strand_plus", "strand_minus", "flags_set_n", "unit_genes", "members_in_module", "Gar_copies", "Mac_copies", "l104__members_without_gene_model", "l104__members_without_sequence_class", "l104__members_strand_not_recorded",
         "l104__members_strand_from_annotation_record", "l104__strand_runs_counted_here", "l104__strand_runs_without_the_members_with_annotation_strand", "l104__n_strand_runs", "l104__strand_runs_if_a_copy_without_strand_is_its_own_run",
         "l104__boundary_other_genes", "l104__members_in_sd_blocks", "l104__intervening_other_family_unit", "l104__intervening_same_family_unit", "l104__intervening_no_catalogue_label", "l104__classes_within_cluster_pool",
         "l104__largest_class_within_cluster_pool", "l104__largest_class_unit_pool", "l104__unit_candidates_not_counted_inside_the_boundary_step", "sd_org__modal_unit_whole_member_genes"}
PERCENT = {"identity_pct", "support_SH_aLRT", "support_UFBoot"}


def unit_of(c):
    if c in BP:
        return "bp"
    if c in FRACTION:
        return "fraction 0 to 1"
    if c in PROB:
        return "probability 0 to 1"
    if c in RANK:
        return "rank"
    if c in MODEL:
        return "axis score of the model (no unit)"
    if c == "evidence_tier":
        return "ordinal 0 to 3 (0 = not counted; 1 to 3 in falling order of evidence)"
    if c in PERCENT or c.endswith("_pct"):
        return "percent"
    if c in COUNT or re.match(r"n_|count_|(sd_org__)?(n_|sd_pairs_)", c) or c.startswith("l104__n_"):
        return "count"
    return "none"


SD_ORG = {
    "sd_organisation_class_PROPOSAL": "descriptive class of the SD layout at the cluster, first rule that applies: cluster inside one large SD end / SD pairs with both ends inside the same cluster / one end inside, partner in another cluster of the same family / one end inside, partner outside any cluster of the family / SD ends overlap the cluster span beyond its limits only / no SD inside; class names are proposals",
    "sd_organisation_class_without_self_overlapping_pairs_PROPOSAL": "the same class when pairs whose two ends overlap each other are left out of 'both ends inside'; a cluster held by such pairs only has a class of its own",
    "all_classes_that_apply": "every class of the SD layout that the cluster meets, not only the first",
    "sd_pairs_with_an_end_in_cluster": "SD pairs with at least one end overlapping the cluster span (>= 1 bp)",
    "sd_pairs_both_ends_inside": "SD pairs whose two ends lie completely inside the span (= sd_pairs_contained_in_span)",
    "sd_pairs_both_ends_inside_ends_overlap_each_other": "of the pairs completely inside the span, those whose two ends share at least 1 bp",
    "sd_pairs_both_ends_inside_separate_ends": "of the pairs completely inside the span, those with two separate ends",
    "sd_pairs_one_end_inside": "SD pairs with exactly one end overlapping the span (= sd_pairs_one_end_in_cluster)",
    "sd_pairs_partner_in_other_cluster_same_family": "SD pairs with one end here and the other end in another cluster of the same family",
    "sd_pairs_partner_outside_clusters_of_family": "SD pairs with one end here and the other end outside every cluster of the family",
    "cluster_inside_one_SD_end": "yes / no: one end of an SD pair contains the whole cluster span",
    "share_of_span_covered_by_intra_cluster_pairs_pct": "bp of the span covered by the ends of the pairs completely inside it, percent of the span",
    "share_of_member_genes_overlapped_by_intra_cluster_pairs_pct": "member genes overlapped by an end of a pair completely inside the span, percent of the member genes",
    "modal_unit_whole_member_genes": "most frequent number of whole member genes per end among the pairs completely inside the span, or words",
    "n_recurrent_modules_display_cutoff": "repeated blocks of the class path at the display cut-off" + NOT_UNIT,
    "n_recurrent_modules_called": "of them, blocks whose order test passed at nominal P <= 0.01" + NOT_UNIT,
    "share_of_modules_overlapped_by_intra_cluster_SD_ends_pct": "repeated blocks whose member ranks are overlapped by an end of a pair completely inside the span, percent of the blocks" + NOT_UNIT,
    "share_of_called_modules_overlapped_by_intra_cluster_SD_ends_pct": "the same over the called blocks only" + NOT_UNIT,
    "share_of_module_copies_that_coincide_with_SD_ends": "not assessable in the source: the module table stores the span of a block, not the interval of each repeat copy",
    "n_class_path_subarray_boundaries": "boundaries of the segmentation of the class path (identity cut-off 0.7)" + NOT_UNIT,
    "n_spacing_segmentation_splits": "splits of the segmentation by member spacing" + NOT_UNIT,
    "n_spacing_boundaries": "long steps between members that carry a spacing structure" + NOT_UNIT,
    "spacing_segmentation_split_without_spacing_boundary": "yes / no: the spacing segmentation splits the cluster while the spacing table reports no boundary" + NOT_UNIT,
    "pattern_flags": "pattern flags that are set in the organisation run of the label clusters" + NOT_UNIT,
    "intra_cluster_pairs": "ids of the SD pairs completely inside the span, or none",
    "status": "status label of the SD output set",
}
L104 = {
    "members_without_gene_model": "member copies without a gene model (they enter the path with their locus interval)",
    "members_without_sequence_class": "member copies without a sequence class (token nc: no protein)",
    "members_strand_not_recorded": "member copies without a recorded strand",
    "members_strand_from_annotation_record": "member copies whose strand is taken from the annotation record because copies.tsv records none",
    "strand_runs_counted_here": "runs of consecutive members on one strand, members without a recorded strand left out",
    "strand_runs_without_the_members_with_annotation_strand": "the same without the members whose strand comes from the annotation record",
    "n_classes_gfcarch_with_own_class_per_member_without_protein": "sequence classes as gfcarch counts them: every member without a protein is one class of its own",
    "module_test": "tested, or not tested with the reason (minimum 6 members): order tests of the repeated blocks",
    "spacing_test": "tested, or not tested with the reason (minimum 6 members): test of the member spacing",
    "boundary_step_bp": "length of the longest step between two consecutive members that was tested as a boundary, or words",
    "boundary_other_genes": "other genes inside that step, or words",
    "q_position_null": "Benjamini-Hochberg q of that step under the random-position null, or words",
    "q_step_shuffle_null": "Benjamini-Hochberg q of that step under the step-shuffle null, or words",
    "n_strand_runs": "runs of consecutive members on one strand, as stored by the organisation run",
    "flags_not_evaluable": "pattern flags that could not be evaluated for the cluster",
    "members_in_sd_blocks": "member copies inside the SD blocks read by the organisation run" + PV,
    "spacer_c20_containment_median": "median over consecutive spacers of the containment of 20-bp words, 0 to 1, or words",
    "intervening_other_family_unit": "genes of another family label between the members",
    "intervening_same_family_unit": "genes that carry a label of the same family unit and are not members, between the members (a copy of record with a unit record nested in it is one of them: see copies_of_record_not_unit_member)",
    "intervening_no_catalogue_label": "genes without a catalogue label between the members",
    "projection_state": "projected onto the model of the label clusters, or not projected with the reason (minimum 5 members)",
    "PC1": "score on axis 1 of the model of the label clusters, every member without protein counted as a class of its own, or words",
    "PC2": "score on axis 2 of the model of the label clusters, every member without protein counted as a class of its own, or words",
    "nearest_record_cluster": "label cluster nearest in the model space, or words",
    "module_P_nominal": "nominal P of the order-tested block with the smallest P, or words",
    "module_q_BH": "Benjamini-Hochberg q of that block over the order tests of the run, or words",
    "module_row_with_smallest_P": "id and kind of that block, or words",
    "classes_within_cluster_pool": "sequence classes when the pool is the cluster alone",
    "largest_class_within_cluster_pool": "members of the largest class when the pool is the cluster alone",
    "largest_class_unit_pool": "members of the cluster in its largest class when the pool is the family unit over both haplotypes",
    "share_members_without_sequence_class": "members without a sequence class over all members",
    "ge_20pct_members_without_sequence_class": "yes / no: 20 percent or more of the members have no sequence class",
    "projection_state_classes_over_members_with_protein": "state of the projection whose class-dependent features use the members with a protein only",
    "PC1_classes_over_members_with_protein": "score on axis 1, class-dependent features over the members with a protein (the set to show), or words",
    "PC2_classes_over_members_with_protein": "score on axis 2, class-dependent features over the members with a protein (the set to show), or words",
    "projection_set_to_show": "which of the two sets of scores is the one to show, with the reason",
    "copies_of_record_not_unit_member": "copies of the label-cluster table inside the span that are not members of the unit cluster (a record of the unit is nested in them), or none",
    "interruption_features_without_them": "interruption features with and without those copies, or not applicable",
    "strand_runs_if_a_copy_without_strand_is_its_own_run": "strand runs when a member without a recorded strand is counted as a run of its own",
    "unit_candidates_not_counted_inside_the_boundary_step": "records of the unit that are not counted inside the longest step, or words",
    "notes": "notes of the run on the cluster, or none",
}


def definition(c):
    if c.startswith("sd_org__") and c[8:] in SD_ORG:
        return SD_ORG[c[8:]] + PV
    if c.startswith("l104__") and c[6:] in L104:
        return L104[c[6:]] + UNIT_ONLY
    if c.startswith("ipr__"):
        return "gene-level InterProScan field " + c[5:] + " of the gene"
    if c.startswith("count_"):
        return "annotated genes of the orthogroup in " + c[6:].replace("_", " ")
    return ""


def allowed(vals, typ):
    """allowed values from ALL rows: the list for a short vocabulary, else the range of the numbers and the words that stand for a missing value"""
    uniq = sorted(set(vals))
    num = []; words = []
    for u in uniq:
        (num if re.fullmatch(r"-?\d+(\.\d+)?(e[-+]?\d+)?|-?\.\d+", u) else words).append(u)
    ls = lambda w: "; ".join(w)
    if num and (typ != "text" or len(num) > 8):
        rng = f"numbers from {min(num, key=float)} to {max(num, key=float)}"
        if not words:
            return rng
        return rng + ("; or the words: " + ls(words) if len(words) <= 6 and all(len(w) < 200 for w in words) else f"; or words ({len(words)} different texts)")
    if 0 < len(uniq) <= 15 and all(len(u) < 200 for u in uniq):
        return ls(uniq)
    return f"identifiers or free text ({len(uniq)} different values)"
