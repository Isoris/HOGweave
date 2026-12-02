#!/usr/bin/env bash
# Lane L90 Part 2, check family CYS in the mirror: steps 0-6 + maps. A step that stops on memory (exit code 3 = the step's own
# memory stop: nothing started, nothing written) is started again after 30 s, as its message says; any other failure ends the chain.
# No new step after 08:36 (3 h after the lane began). Memory stop of the steps: 700 MB instead of 1,000 MB {deviation, logged}.
M='D:/_WL_GFC_SD_closure_2026-11-29_data/L90_2026-12-02/MIRROR_gfc073'; L='D:/_WL_GFC_SD_closure_2026-11-29_data/L90_2026-12-02'
MW='D:\_WL_GFC_SD_closure_2026-11-29_data\L90_2026-12-02\MIRROR_gfc073'
C=/f/data/_WL_GFC_SD_closure_2026-11-29/L90_locus_maps_and_hogweave_more_families/code
FAM=CYS; Q=$L/log_CYS_chain.txt; LIMIT=0836
ok() { [ "$(date +%H%M)" -lt "$LIMIT" ]; }
say() { echo "$(date +%H:%M:%S) $*" >> $Q; }
step() { n=$1; shift
  while true; do
    ok || { say "$n NOT STARTED: after the 3-h mark"; return 9; }
    "$@" > $L/log_${FAM}_$n.txt 2>&1; e=$?
    [ $e -eq 3 ] && { say "$n memory stop (exit 3), waiting"; sleep 30; continue; }
    say "$n exit $e"; return $e
  done; }
cd $M/L13_orthogroup_HOG_inputs_inventory/code && step step0_l13 python -X utf8 l13_extend.py --family $FAM --min-free-mb 700 || exit 1
cd $M/L08_copy_catalogue_hog_graph/code || exit 1
step step1a_cut_fixtures python -X utf8 -B validation/cut_family_fixtures.py --family $FAM --l13-table "$MW\\L13_orthogroup_HOG_inputs_inventory\\RESULTS\\${FAM}_GROUPS_2026-12-02.tsv" || exit 1
step step1c_cut_pangenes python -X utf8 -B validation/cut_pangenes.py --family $FAM || exit 1
step step1b_cut_domains python -X utf8 -B validation/cut_domains.py --family $FAM || exit 1
step step2_b2 python -X utf8 -B validation/b2_family_repertoire.py --family $FAM --min-free-mb 700 || exit 1
step step2b_cut7sp python -X utf8 -B validation/cut_7sp_trees.py --family $FAM || exit 1
step step3_b5 python -X utf8 -B validation/b5_og_network_subsets.py --family $FAM --min-free-mb 700 || exit 1
cd $M/L14_tree_rebuild_TRIM_CTL/code || exit 1
step step4b_plan python -X utf8 -B l14_20_stage2.py plan --family $FAM || exit 1
for i in $(seq 1 80); do
  python -X utf8 -B l14_20_stage2.py validate --family $FAM 2>/dev/null | grep -q "no result yet" || break
  ok || { say "trees: jobs left, no new job after the 3-h mark"; exit 1; }
  f=$(python -B -c "import psutil;print(int(psutil.virtual_memory().available/1e6))")
  if [ "$f" -ge 700 ]; then say "run-local (free $f MB)"; python -X utf8 -B l14_20_stage2.py run-local --family $FAM --min-free-mb 700 --max-hours 0.5 >> $L/log_${FAM}_step4d_run_local.txt 2>&1; else sleep 30; fi
done
python -X utf8 -B l14_20_stage2.py validate --family $FAM 2>/dev/null | grep -q "no result yet" && { say "trees not all done"; exit 1; }
python -X utf8 -B l14_20_stage2.py validate --family $FAM > $L/log_${FAM}_step4f_validate.txt 2>&1
python -X utf8 -B l14_20_stage2.py stage-b4 --family $FAM > $L/log_${FAM}_step4f_stage_b4.txt 2>&1
cd $M/L08_copy_catalogue_hog_graph/code || exit 1
python -X utf8 -B validation/b4_rebuilt_trees.py --family $FAM --trees-dir "$MW\\data\\_WL_tree_rebuild_${FAM}_2026-12-02\\b4_trees" --label L90_CHECK_${FAM}_T1_17taxa_gfc073_2026-12-02 > $L/log_${FAM}_step5_b4_T1.txt 2>&1; say "b4 T1 exit $?"
python -X utf8 -B validation/b4_rebuilt_trees.py --family $FAM --trees-dir "$MW\\data\\_WL_tree_rebuild_${FAM}_2026-12-02\\b4_trees_13taxa" --label L90_CHECK_${FAM}_13taxa_gfc073_2026-12-02 > $L/log_${FAM}_step5_b4_13taxa.txt 2>&1; say "b4 13 taxa exit $?"
cd $M/L35_HOGweave_cluster_matrices_network/code || exit 1
python -X utf8 -B run_hogweave.py --run-dir "$MW\\L08_copy_catalogue_hog_graph\\RESULTS\\rebuilt_trees_${FAM}_L90check_2026-12-02\\L90_CHECK_${FAM}_T1_17taxa_gfc073_2026-12-02" --families $FAM > $L/log_${FAM}_step6_hogweave.txt 2>&1; say "hogweave exit $?"
export L90_L22_CODE="$MW\\L22_FC10_microsynteny_hog_glyphs\\code" L90_CHECK=1 L90_RUN="L90_CHECK_${FAM}_T1_17taxa_gfc073_2026-12-02" L90_OUT='D:\_WL_GFC_SD_closure_2026-11-29_data\L90_2026-12-02\locus_maps_checkrun' L90_WAIT_MIN=60
export L90_HW="$MW\\data\\L35_hogweave_out\\CHECK_L90_CHECK_${FAM}_T1_17taxa_gfc073_2026-12-02"
cd $C && python -B -X utf8 l90_locus_maps_record.py maps --family $FAM > $L/log_maps_check_$FAM.txt 2>&1; python -B -X utf8 l90_locus_maps_record.py merge --family $FAM > $L/log_merge_check_$FAM.txt 2>&1
python -B -X utf8 l90_locus_maps_record.py maps --family MYG --force > $L/log_maps_check_MYG_2.txt 2>&1; python -B -X utf8 l90_locus_maps_record.py merge --family MYG > $L/log_merge_check_MYG.txt 2>&1
unset L90_L22_CODE L90_CHECK L90_RUN L90_OUT L90_HW
python -B -X utf8 l90_part2_headline.py MYG CYS > $L/log_part2_headline.txt 2>&1
say "CYS CHAIN DONE"
