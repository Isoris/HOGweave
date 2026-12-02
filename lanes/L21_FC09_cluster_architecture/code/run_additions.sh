#!/bin/bash
# gfcarch 0.2.0 additions on one finished run, one process, memory rule of the coordinator (1 Dec):
# a run stops by itself under 500 MB free; this wrapper waits until 1 GB is free (coordinator, 1 Dec 10:55) and resumes from the checkpoint.
# usage (from code/):  bash run_additions.sh run_W32_gap500kb_baseline [steps ...]
cd "$(dirname "$0")" || exit 1
run=$1; shift
log=../RESULTS/additions_2026-12-01/run_additions_${run}.log
mkdir -p ../RESULTS/additions_2026-12-01
lock=../RESULTS/additions_2026-12-01/.lock_${run}
if ! mkdir "$lock" 2>/dev/null; then
  echo "$(date '+%H:%M:%S') another instance holds $lock: not started (remove the folder if no run is alive)" >> "$log"
  exit 5
fi
trap 'rmdir "$lock" 2>/dev/null' EXIT
n=0
while [ $n -lt 400 ]; do
  n=$((n + 1))
  free=$(python -B tools/free_mb.py)
  if [ "$free" -lt 1000 ]; then
    echo "$(date '+%H:%M:%S') waiting: free memory ${free} MB < 1000" >> "$log"
    sleep 45
    continue
  fi
  echo "$(date '+%H:%M:%S') start / resume (free ${free} MB): steps ${*:-all}" >> "$log"
  if [ $# -gt 0 ]; then
    python -B gfc_arch_additions.py run --run ../RESULTS/"$run" --steps "$@" >> "$log" 2>&1
  else
    python -B gfc_arch_additions.py run --run ../RESULTS/"$run" >> "$log" 2>&1
  fi
  rc=$?
  if [ $rc -ne 3 ]; then
    echo "$(date '+%H:%M:%S') finished with exit code $rc" >> "$log"
    exit $rc
  fi
  sleep 30
done
echo "$(date '+%H:%M:%S') gave up after $n rounds" >> "$log"
exit 4
