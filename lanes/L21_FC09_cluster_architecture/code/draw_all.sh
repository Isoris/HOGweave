#!/bin/bash
# figures + gallery of every run (after the controls table exists it is copied into each run folder first)
cd "$(dirname "$0")"
R=../RESULTS
for n in "$@"; do
  [ -f $R/controls/architecture_control_results.tsv ] && cp $R/controls/architecture_control_results.tsv $R/run_$n/
  python -B -W ignore gfc_arch.py figures --out $R/run_$n --examples trim16 "tripartite motif-containing 16" > $R/run_$n/figures.log 2>&1
  echo "figures $n finished $(date)" >> $R/run_all.log
done
