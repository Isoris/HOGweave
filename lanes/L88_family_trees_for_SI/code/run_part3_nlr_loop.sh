#!/bin/sh
# L88 Part 3b: calls run-local again whenever at least MINFREE MB are free, until the 19 local jobs are finished or the budget (seconds) is used.
# The runner itself stops before a job under its memory rule (tree_jobs.min_free_mb = 1000 MB of the NLR definition; not lowered here).
WL=F:/data/_WL_GFC_SD_closure_2026-11-29
LOG=$WL/L88_family_trees_for_SI/RESULTS/logs_NLR_checkrun
S2=D:/_WL_tree_rebuild_NLR_2026-12-01/stage2
BUDGET=${1:-10800}; MINFREE=${2:-1050}; T0=$(date +%s)
free() { powershell -NoProfile -Command "[int]((Get-CimInstance Win32_OperatingSystem).FreePhysicalMemory/1KB)" | tr -d '\r'; }
ndone() { ls $S2/*/*.run.json 2>/dev/null | wc -l; }
while :; do
  n=$(ndone); now=$(date +%s)
  if [ "$n" -ge 19 ]; then echo "$(date +%H:%M:%S) ALL_LOCAL_DONE $n" | tee -a $LOG/loop.log; break; fi
  if [ $((now - T0)) -ge "$BUDGET" ]; then echo "$(date +%H:%M:%S) BUDGET_USED finished $n of 19" | tee -a $LOG/loop.log; break; fi
  f=$(free)
  if [ "$f" -ge "$MINFREE" ]; then
    echo "$(date +%H:%M:%S) free $f MB, finished $n: calling run-local" >> $LOG/loop.log
    sh $WL/L88_family_trees_for_SI/code/run_part3_nlr_local.sh run >> $LOG/loop.log 2>&1
  else
    echo "$(date +%H:%M:%S) free $f MB < $MINFREE, finished $n: waiting" >> $LOG/loop.log
  fi
  sleep 30
done
