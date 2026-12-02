#!/usr/bin/env bash
# Lane L90, 2 Dec 2026, second queue (starts when the first queue has ended): one process of this lane at a time.
# No NEW step is started after 08:36 (3 h after the lane began, coordinator condition 7); a step that is running finishes.
# 1. locus maps of the check family MYG with its tree-group layer (check run, labels C);
# 2. check family CYS: steps 0-3, plan, local trees, group assignment, hogweave, maps (memory stop of the steps lowered from the
#    1,000 MB of the definition proposal to 700 MB: free memory stayed between 0.2 and 1.1 GB all morning {deviation, logged});
# 3. orthogroup-layer maps of the other classes with the time left; 4. merge + headline tables.
M='D:/_WL_GFC_SD_closure_2026-11-29_data/L90_2026-12-02/MIRROR_gfc073'; L='D:/_WL_GFC_SD_closure_2026-11-29_data/L90_2026-12-02'
MW='D:\_WL_GFC_SD_closure_2026-11-29_data\L90_2026-12-02\MIRROR_gfc073'
C=/f/data/_WL_GFC_SD_closure_2026-11-29/L90_locus_maps_and_hogweave_more_families/code
Q=$L/log_queue2.txt
LIMIT=0836
ok() { [ "$(date +%H%M)" -lt "$LIMIT" ]; }
say() { echo "$(date +%H:%M:%S) $*" >> $Q; }
until [ -f $L/log_queue_done.txt ]; do sleep 20; done
export L90_WAIT_MIN=60
maps_check() {   # $1 family
  export L90_L22_CODE="$MW\\L22_FC10_microsynteny_hog_glyphs\\code" L90_CHECK=1 L90_RUN="L90_CHECK_$1_T1_17taxa_gfc073_2026-12-02" L90_OUT='D:\_WL_GFC_SD_closure_2026-11-29_data\L90_2026-12-02\locus_maps_checkrun'
  export L90_HW="$MW\\data\\L35_hogweave_out\\CHECK_L90_CHECK_$1_T1_17taxa_gfc073_2026-12-02"
  (cd $C && python -B -X utf8 l90_locus_maps_record.py maps --family $1 > $L/log_maps_check_$1.txt 2>&1; python -B -X utf8 l90_locus_maps_record.py merge --family $1 > $L/log_merge_check_$1.txt 2>&1)
  unset L90_L22_CODE L90_CHECK L90_RUN L90_OUT L90_HW
}
if ok; then say "MYG maps (check run)"; maps_check MYG; say "MYG maps exit $?"; fi
# ---- CYS
FAM=CYS
step() { n=$1; shift; ok || { say "$FAM $n NOT STARTED: after the 3-h mark"; return 9; }; say "$FAM $n start"; "$@" > $L/log_${FAM}_$n.txt 2>&1; e=$?; say "$FAM $n exit $e"; return $e; }
run_cys() {
  cd $M/L13_orthogroup_HOG_inputs_inventory/code && step step0_l13 python -X utf8 l13_extend.py --family $FAM --min-free-mb 700 || return 1
  cd $M/L08_copy_catalogue_hog_graph/code || return 1
  step step1a_cut_fixtures python -X utf8 -B validation/cut_family_fixtures.py --family $FAM --l13-table "$MW\\L13_orthogroup_HOG_inputs_inventory\\RESULTS\\${FAM}_GROUPS_2026-12-02.tsv" || return 1
  step step1c_cut_pangenes python -X utf8 -B validation/cut_pangenes.py --family $FAM || return 1
  step step1b_cut_domains python -X utf8 -B validation/cut_domains.py --family $FAM || return 1
  step step2_b2 python -X utf8 -B validation/b2_family_repertoire.py --family $FAM --min-free-mb 700 || return 1
  step step2b_cut7sp python -X utf8 -B validation/cut_7sp_trees.py --family $FAM || return 1
  step step3_b5 python -X utf8 -B validation/b5_og_network_subsets.py --family $FAM --min-free-mb 700 || return 1
  cd $M/L14_tree_rebuild_TRIM_CTL/code || return 1
  step step4b_plan python -X utf8 -B l14_20_stage2.py plan --family $FAM || return 1
  for i in $(seq 1 60); do
    python -X utf8 -B l14_20_stage2.py validate --family $FAM 2>/dev/null | grep -q "no result yet" || break
    ok || { say "$FAM trees: jobs left, no new job after the 3-h mark"; return 1; }
    f=$(python -B -c "import psutil;print(int(psutil.virtual_memory().available/1e6))")
    if [ "$f" -ge 700 ]; then say "$FAM run-local (free $f MB)"; python -X utf8 -B l14_20_stage2.py run-local --family $FAM --min-free-mb 700 >> $L/log_${FAM}_step4d_run_local.txt 2>&1; else sleep 30; fi
  done
  python -X utf8 -B l14_20_stage2.py validate --family $FAM 2>/dev/null | grep -q "no result yet" && { say "$FAM trees not all done"; return 1; }
  python -X utf8 -B l14_20_stage2.py validate --family $FAM > $L/log_${FAM}_step4f_validate.txt 2>&1
  python -X utf8 -B l14_20_stage2.py stage-b4 --family $FAM > $L/log_${FAM}_step4f_stage_b4.txt 2>&1
  cd $M/L08_copy_catalogue_hog_graph/code || return 1
  say "$FAM b4"; python -X utf8 -B validation/b4_rebuilt_trees.py --family $FAM --trees-dir "$MW\\data\\_WL_tree_rebuild_${FAM}_2026-12-02\\b4_trees" --label L90_CHECK_${FAM}_T1_17taxa_gfc073_2026-12-02 > $L/log_${FAM}_step5_b4_T1.txt 2>&1 || return 1
  python -X utf8 -B validation/b4_rebuilt_trees.py --family $FAM --trees-dir "$MW\\data\\_WL_tree_rebuild_${FAM}_2026-12-02\\b4_trees_13taxa" --label L90_CHECK_${FAM}_13taxa_gfc073_2026-12-02 > $L/log_${FAM}_step5_b4_13taxa.txt 2>&1
  cd $M/L35_HOGweave_cluster_matrices_network/code || return 1
  say "$FAM hogweave"; python -X utf8 -B run_hogweave.py --run-dir "$MW\\L08_copy_catalogue_hog_graph\\RESULTS\\rebuilt_trees_${FAM}_L90check_2026-12-02\\L90_CHECK_${FAM}_T1_17taxa_gfc073_2026-12-02" --families $FAM > $L/log_${FAM}_step6_hogweave.txt 2>&1 || return 1
  say "$FAM maps (check run)"; maps_check $FAM
}
if ok; then run_cys; say "CYS chain ended with $?"; fi
cd $C
python -B -X utf8 l90_part2_headline.py MYG CYS > $L/log_part2_headline.txt 2>&1
# ---- orthogroup-layer maps of the other classes: one step, started only before the mark, with a budget that ends 20 min after it at the latest
if ok; then
  now=$(date +%H%M); left=$(( (10#${LIMIT:0:2} * 60 + 10#${LIMIT:2:2}) - (10#${now:0:2} * 60 + 10#${now:2:2}) + 20 ))
  say "orthogroup-layer maps, budget $left min"; python -B -X utf8 l90_locus_maps_og_classes.py maps --minutes $left --max-pages-per-class 6 > $L/log_maps_OG_classes.txt 2>&1
fi
python -B -X utf8 l90_locus_maps_og_classes.py merge > $L/log_merge_OG_classes.txt 2>&1
say "QUEUE2 DONE"
