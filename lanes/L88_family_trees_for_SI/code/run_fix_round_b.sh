#!/bin/sh
# The PNG folders of record are <stem>_pages_2026-12-02_b_final (EXTRA="--pages-dir-tag _final"); the folders ..._b hold test renders with other page numbers.
# L88 fix round b: figures only (suffix _b; the checked files of the first round are not overwritten). Usage: sh run_fix_round_b.sh TRIM|CTL|NLR [subset ids]
WL=F:/data/_WL_GFC_SD_closure_2026-11-29
LD=D:/_WL_GFC_SD_closure_2026-11-29_data/L35_2026-12-01/RECORD_L14_RECORD_T1_17taxa_gfc071_2026-12-01
FAM=$1
ONLY=""; [ -n "$2" ] && ONLY="--only $2"
if [ "$FAM" = "NLR" ]; then
  python -B -X utf8 $WL/L88_family_trees_for_SI/code/l88_family_trees_b.py --family NLR \
    --b4 $WL/L08_copy_catalogue_hog_graph/RESULTS/rebuilt_trees_NLR_2026-12-01/NLR_CHECK_T1_17taxa_gfc075_2026-12-02_not_of_record \
    --cluster-intervals $WL/L21_FC09_cluster_architecture/RESULTS/additions_fix_2026-12-01/run_L24_gap500kb_record/cluster_pattern_flags.tsv --cluster-family-ids GFC012,GFC015 \
    --out $WL/L88_family_trees_for_SI/RESULTS --run-label "check run, gfcgraph 0.7.5, not of record" --not-of-record --stem SuppFig_tree_NLR_checkrun $ONLY $EXTRA
else
  python -B -X utf8 $WL/L88_family_trees_for_SI/code/l88_family_trees_b.py --family $FAM \
    --b4 $WL/L08_copy_catalogue_hog_graph/RESULTS/rebuilt_trees_TRIM_CTL_2026-11-29/L14_RECORD_T1_17taxa_gfc071_2026-12-01 \
    --loci $LD/$FAM/locus_membership_${FAM}_RECORD_L14_RECORD_T1_17taxa_gfc071_2026-12-01_2026-12-01.tsv \
    --out $WL/L88_family_trees_for_SI/RESULTS --run-label "run of record, gfcgraph 0.7.1" --stem SuppFig_tree_$FAM $ONLY $EXTRA
fi
