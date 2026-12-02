#!/bin/sh
# L88 Part 3c: NLR tree pages from the CHECK RUN (gfcgraph 0.7.5, not of record). Cluster strip = clusters of the labels GFC012 / GFC015 in the
# 500-kb cluster table of L21 (a copy is placed by its coordinates), because HOGweave has no NLR locus table. Mark = Gar copies inside inversion A18.
WL=F:/data/_WL_GFC_SD_closure_2026-11-29
B4=$WL/L08_copy_catalogue_hog_graph/RESULTS/rebuilt_trees_NLR_2026-12-01/NLR_CHECK_T1_17taxa_gfc075_2026-12-02_not_of_record
[ -n "$B4DIR" ] && B4=$B4DIR
python -B -X utf8 $WL/L88_family_trees_for_SI/code/l88_family_trees.py --family NLR --b4 $B4 \
  --cluster-intervals $WL/L21_FC09_cluster_architecture/RESULTS/additions_fix_2026-12-01/run_L24_gap500kb_record/cluster_pattern_flags.tsv --cluster-family-ids GFC012,GFC015 \
  --out $WL/L88_family_trees_for_SI/RESULTS --run-label "check run, gfcgraph 0.7.5, not of record" --not-of-record --stem SuppFig_tree_NLR_checkrun $EXTRA
