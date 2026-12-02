#!/bin/sh
# L88 Part 3b, second driver: one job per call (run-local --only JOB), 17-taxon jobs first (they feed the figure), then the 13-taxon jobs.
# NLR_S09_17taxa_T1 is left out: IQ-TREE stops on it ("It makes no sense to perform bootstrap with less than 4 sequences": 5 sequences, fewer than
# 4 distinct after the column rule, 11 columns), the runner then starts it again at every call. The memory rule of the runner (1000 MB) is kept.
WL=F:/data/_WL_GFC_SD_closure_2026-11-29
LOG=$WL/L88_family_trees_for_SI/RESULTS/logs_NLR_checkrun
S2=D:/_WL_tree_rebuild_NLR_2026-12-01/stage2
L14=$WL/L14_tree_rebuild_TRIM_CTL/code
BUDGET=${1:-7200}; MINFREE=${2:-1050}; T0=$(date +%s)
JOBS="NLR_S05_17taxa_T1 NLR_S12_17taxa_T1 NLR_S06_17taxa_T1 NLR_S08_17taxa_T1 NLR_S11_17taxa_T1 NLR_S04_17taxa_T1 NLR_S03_17taxa_T1 NLR_S05_13taxa_T1 NLR_S12_13taxa_T1 NLR_S06_13taxa_T1 NLR_S08_13taxa_T1 NLR_S11_13taxa_T1 NLR_S04_13taxa_T1 NLR_S03_13taxa_T1"
free() { powershell -NoProfile -Command "[int]((Get-CimInstance Win32_OperatingSystem).FreePhysicalMemory/1KB)" | tr -d '\r'; }
for J in $JOBS; do
  tries=0
  while [ ! -f $S2/$J/$J.iqtree ]; do
    now=$(date +%s)
    if [ $((now - T0)) -ge "$BUDGET" ]; then echo "$(date +%H:%M:%S) BUDGET_USED before $J" | tee -a $LOG/loop2.log; exit 0; fi
    if [ $tries -ge 3 ]; then echo "$(date +%H:%M:%S) GIVE_UP $J after 3 calls without a tree" | tee -a $LOG/loop2.log; break; fi
    f=$(free)
    if [ "$f" -ge "$MINFREE" ]; then
      echo "$(date +%H:%M:%S) free $f MB: run-local --only $J" >> $LOG/loop2.log
      python -X utf8 -B $L14/l14_20_stage2.py run-local --family NLR --max-hours 3 --only $J >> $LOG/4d_run_local.stdout.txt 2>> $LOG/4d_run_local.stderr.txt
      echo "$(date +%H:%M:%S) exit $? $J tree: $(ls $S2/$J/$J.treefile 2>/dev/null | wc -l)" >> $LOG/loop2.log
      if grep -q "start $J" $LOG/4d_run_local.stdout.txt; then tries=$(grep -c "done $J" $LOG/4d_run_local.stdout.txt); fi
    else
      sleep 20
    fi
  done
done
echo "$(date +%H:%M:%S) LOOP2_END trees: $(ls $S2/*/*.treefile 2>/dev/null | wc -l)" | tee -a $LOG/loop2.log
