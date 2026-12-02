#!/usr/bin/env bash
# Lane L90 Part 2, check family MYG, steps 4f-6 in the mirror (gfcgraph 0.7.3 lane copy; hogweave 0.1.1 lane copy). One step after the other.
# Label of every output: check run, gfcgraph 0.7.3 lane copy (configuration of record), new family, definition proposed, not of record.
M='D:/_WL_GFC_SD_closure_2026-11-29_data/L90_2026-12-02/MIRROR_gfc073'; L='D:/_WL_GFC_SD_closure_2026-11-29_data/L90_2026-12-02'
MW='D:\_WL_GFC_SD_closure_2026-11-29_data\L90_2026-12-02\MIRROR_gfc073'
T1=L90_CHECK_MYG_T1_17taxa_gfc073_2026-12-02; T13=L90_CHECK_MYG_13taxa_gfc073_2026-12-02
cd $M/L14_tree_rebuild_TRIM_CTL/code || exit 1
python -X utf8 -B l14_20_stage2.py validate --family MYG > $L/log_MYG_step4f_validate.txt 2>&1; echo "validate exit $?"
python -X utf8 -B l14_20_stage2.py stage-b4 --family MYG > $L/log_MYG_step4f_stage_b4.txt 2>&1; echo "stage-b4 exit $?"
cd $M/L08_copy_catalogue_hog_graph/code || exit 1
python -X utf8 -B validation/b4_rebuilt_trees.py --family MYG --trees-dir "$MW\\data\\_WL_tree_rebuild_MYG_2026-12-02\\b4_trees" --label $T1 > $L/log_MYG_step5_b4_T1.txt 2>&1; echo "b4 T1 exit $?"
python -X utf8 -B validation/b4_rebuilt_trees.py --family MYG --trees-dir "$MW\\data\\_WL_tree_rebuild_MYG_2026-12-02\\b4_trees_13taxa" --label $T13 > $L/log_MYG_step5_b4_13taxa.txt 2>&1; echo "b4 13 taxa exit $?"
ls $M/L08_copy_catalogue_hog_graph/RESULTS/
cd $M/L35_HOGweave_cluster_matrices_network/code || exit 1
python -X utf8 -B run_hogweave.py --run-dir "$MW\\L08_copy_catalogue_hog_graph\\RESULTS\\rebuilt_trees_MYG_L90check_2026-12-02\\$T1" --families MYG > $L/log_MYG_step6_hogweave.txt 2>&1; echo "hogweave exit $?"
tail -5 $L/log_MYG_step6_hogweave.txt | cut -c1-400
