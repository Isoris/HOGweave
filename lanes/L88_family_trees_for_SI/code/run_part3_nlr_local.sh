#!/bin/sh
# L88 Part 3b: the LOCAL NLR tree jobs of the plan (gfcgraph 0.7.5; CHECK RUN, NOT OF RECORD). One python process at a time.
# Steps = prepared commands 4b, 4d, 4f, 5 of L58 PREPARED_COMMANDS_NLR_2026-12-01.md. The 4 Galaxy jobs are never submitted (no --galaxy).
# usage: sh run_part3_nlr_local.sh plan | run | stage | b4      (each step prints its exit code; logs in RESULTS/logs_NLR_checkrun)
WL=F:/data/_WL_GFC_SD_closure_2026-11-29
L14=$WL/L14_tree_rebuild_TRIM_CTL/code
L08=$WL/L08_copy_catalogue_hog_graph/code
LOG=$WL/L88_family_trees_for_SI/RESULTS/logs_NLR_checkrun
mkdir -p $LOG
free() { powershell -NoProfile -Command "[int]((Get-CimInstance Win32_OperatingSystem).FreePhysicalMemory/1KB)" | tr -d '\r'; }
echo "free MB before: $(free)"
case "$1" in
  plan)
    python -X utf8 -B $L14/l14_20_stage2.py plan --family NLR > $LOG/4b_plan.stdout.txt 2> $LOG/4b_plan.stderr.txt; echo "plan exit $?";;
  run)
    python -X utf8 -B $L14/l14_20_stage2.py run-local --family NLR --max-hours 3 >> $LOG/4d_run_local.stdout.txt 2>> $LOG/4d_run_local.stderr.txt; echo "run-local exit $?";;
  stage)
    python -X utf8 -B $L14/l14_20_stage2.py validate --family NLR > $LOG/4f_validate.stdout.txt 2> $LOG/4f_validate.stderr.txt; echo "validate exit $?"
    python -X utf8 -B $L14/l14_20_stage2.py stage-b4 --family NLR > $LOG/4f_stage_b4.stdout.txt 2> $LOG/4f_stage_b4.stderr.txt; echo "stage-b4 exit $?";;
  b4)
    cd $L08 && python -X utf8 -B validation/b4_rebuilt_trees.py --family NLR --trees-dir D:/_WL_tree_rebuild_NLR_2026-12-01/b4_trees \
      --label NLR_CHECK_T1_17taxa_gfc075_2026-12-02_not_of_record > $LOG/5_b4.stdout.txt 2> $LOG/5_b4.stderr.txt; echo "b4 exit $?";;
esac
echo "free MB after: $(free)"
