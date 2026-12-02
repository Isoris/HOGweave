#!/usr/bin/env bash
# Lane L90 Part 2: steps 0-3 (+ tree plan) of a check family in the mirror (gfcgraph 0.7.3 lane copy), the commands of
# L58 PREPARED_COMMANDS with --family <ID>. usage: bash l90_part2_steps0to3.sh CYS
# Each step stops the chain when it fails; a memory stop of a step (exit 3) writes nothing.
FAM=$1; [ -z "$FAM" ] && exit 2
M='D:/_WL_GFC_SD_closure_2026-11-29_data/L90_2026-12-02/MIRROR_gfc073'; L='D:/_WL_GFC_SD_closure_2026-11-29_data/L90_2026-12-02'
MW='D:\_WL_GFC_SD_closure_2026-11-29_data\L90_2026-12-02\MIRROR_gfc073'
step() { n=$1; shift; echo "$(date +%H:%M:%S) $FAM $n"; "$@" > $L/log_${FAM}_$n.txt 2>&1; e=$?; echo "   exit $e"; [ $e -ne 0 ] && { tail -3 $L/log_${FAM}_$n.txt | cut -c1-300; exit $e; }; }
cd $M/L13_orthogroup_HOG_inputs_inventory/code || exit 1
step step0_l13 python -X utf8 l13_extend.py --family $FAM
cd $M/L08_copy_catalogue_hog_graph/code || exit 1
step step1a_cut_fixtures python -X utf8 -B validation/cut_family_fixtures.py --family $FAM --l13-table "$MW\\L13_orthogroup_HOG_inputs_inventory\\RESULTS\\${FAM}_GROUPS_2026-12-02.tsv"
step step1c_cut_pangenes python -X utf8 -B validation/cut_pangenes.py --family $FAM
step step1b_cut_domains python -X utf8 -B validation/cut_domains.py --family $FAM
step step2_b2 python -X utf8 -B validation/b2_family_repertoire.py --family $FAM
step step2b_cut7sp python -X utf8 -B validation/cut_7sp_trees.py --family $FAM
step step3_b5 python -X utf8 -B validation/b5_og_network_subsets.py --family $FAM
cd $M/L14_tree_rebuild_TRIM_CTL/code || exit 1
step step4b_plan python -X utf8 -B l14_20_stage2.py plan --family $FAM
grep -v "^NOTE (gfc" $L/log_${FAM}_step2_b2.txt | tail -4 | cut -c1-400; grep "_S[0-9]* P" $L/log_${FAM}_step3_b5.txt | cut -c1-200
