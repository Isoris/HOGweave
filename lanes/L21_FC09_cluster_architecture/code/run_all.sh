#!/bin/bash
# the runs of 2026-11-30, one process at a time; each run resumes from its checkpoints
cd "$(dirname "$0")"
R=../RESULTS
until [ -f $R/run_FC04_rank_gap2/run_state_location.txt ]; do sleep 20; done
for n in W32_gap500kb_baseline FC04_rank_gap2 FC04_rank_gap1 FC04_rank_gap3; do
  mkdir -p $R/run_$n
  python -B -W ignore gfc_arch.py run --config config/run_$n.json --out $R/run_$n > $R/run_$n/run.log 2>&1
  echo "run $n finished $(date)" >> $R/run_all.log
done
mkdir -p $R/controls
python -B -W ignore gfc_arch.py controls --out $R/controls > $R/controls/controls.log 2>&1
echo "controls finished $(date)" >> $R/run_all.log
