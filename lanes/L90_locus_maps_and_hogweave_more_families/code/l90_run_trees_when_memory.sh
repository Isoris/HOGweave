#!/usr/bin/env bash
# Lane L90: continue the local tree jobs of the check family MYG in the mirror when the runner's own memory rule (1,000 MB free) is met.
# One pass every 60 s, at most 90 passes; a pass that finds less memory starts nothing (the runner prints STOP (memory)). Cause of every
# stop is known (memory held by other lanes): this is a wait, not a blind retry. Stops as soon as no job is left.
M='D:/_WL_GFC_SD_closure_2026-11-29_data/L90_2026-12-02/MIRROR_gfc073'; L='D:/_WL_GFC_SD_closure_2026-11-29_data/L90_2026-12-02'
cd $M/L14_tree_rebuild_TRIM_CTL/code || exit 1
for i in $(seq 1 90); do
  f=$(python -B -c "import psutil;print(int(psutil.virtual_memory().available/1e6))")
  if [ "$f" -ge 1000 ]; then
    python -X utf8 -B l14_20_stage2.py run-local --family MYG >> $L/log_MYG_step4d_run_local.txt 2>&1
  fi
  if ! python -X utf8 -B l14_20_stage2.py validate --family MYG 2>/dev/null | grep -q "no result yet"; then echo "ALL TREES DONE $(date +%H:%M:%S)" >> $L/log_MYG_step4d_run_local.txt; exit 0; fi
  sleep 60
done
echo "WAIT ENDED without all trees $(date +%H:%M:%S)" >> $L/log_MYG_step4d_run_local.txt
