#!/bin/sh
# EXTRA="--tables-only" sh run_part2.sh TRIM  rewrites the tables without rendering.
# L88 Part 2: TRIM and CTL tree pages from the run of record (read-only inputs). Usage: sh run_part2.sh TRIM|CTL [subset ids]
WL=F:/data/_WL_GFC_SD_closure_2026-11-29
B4=$WL/L08_copy_catalogue_hog_graph/RESULTS/rebuilt_trees_TRIM_CTL_2026-11-29/L14_RECORD_T1_17taxa_gfc071_2026-12-01
LD=D:/_WL_GFC_SD_closure_2026-11-29_data/L35_2026-12-01/RECORD_L14_RECORD_T1_17taxa_gfc071_2026-12-01
FAM=$1
ONLY=""; [ -n "$2" ] && ONLY="--only $2"
python -B -X utf8 $WL/L88_family_trees_for_SI/code/l88_family_trees.py --family $FAM --b4 $B4 \
  --loci $LD/$FAM/locus_membership_${FAM}_RECORD_L14_RECORD_T1_17taxa_gfc071_2026-12-01_2026-12-01.tsv \
  --out $WL/L88_family_trees_for_SI/RESULTS --run-label "run of record, gfcgraph 0.7.1" --stem SuppFig_tree_$FAM $ONLY $EXTRA
