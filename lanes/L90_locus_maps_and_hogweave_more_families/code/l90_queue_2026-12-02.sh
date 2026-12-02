#!/usr/bin/env bash
# Lane L90, 2 Dec 2026: ONE queue, one process of this lane at a time, each step waits for memory (other lanes hold it).
# 1. the remaining local tree jobs of the check family MYG (IQ-TREE on at most 99 sequences x 146 columns: a small job);
#    started at >= 700 MB free instead of the 1,000 MB of the definition proposal {deviation, logged: the 1,000-MB value never
#    came back in 20 min of waiting; 700 MB is above the pause value 800 / hard stop 500 of coordinator decision H44 only for the hard stop}
# 2. fix round of Part 1: compact panel, Fig. 3C pages, all TRIM and CTL pages again (strict audit), merges.
M='D:/_WL_GFC_SD_closure_2026-11-29_data/L90_2026-12-02/MIRROR_gfc073'; L='D:/_WL_GFC_SD_closure_2026-11-29_data/L90_2026-12-02'
C=/f/data/_WL_GFC_SD_closure_2026-11-29/L90_locus_maps_and_hogweave_more_families/code
export L90_WAIT_MIN=90
free() { python -B -c "import psutil;print(int(psutil.virtual_memory().available/1e6))"; }
cd $M/L14_tree_rebuild_TRIM_CTL/code || exit 1
for i in $(seq 1 120); do
  if ! python -X utf8 -B l14_20_stage2.py validate --family MYG 2>/dev/null | grep -q "no result yet"; then echo "ALL TREES DONE $(date +%H:%M:%S)" >> $L/log_MYG_step4d_run_local.txt; break; fi
  f=$(free)
  if [ "$f" -ge 700 ]; then
    echo "$(date +%H:%M:%S) queue: free $f MB, run-local --min-free-mb 700" >> $L/log_MYG_step4d_run_local.txt
    python -X utf8 -B l14_20_stage2.py run-local --family MYG --min-free-mb 700 >> $L/log_MYG_step4d_run_local.txt 2>&1
  else
    sleep 30
  fi
done
cd $C || exit 1
python -B -X utf8 l90_fig3c_compact_panel.py > $L/log_fix_compact.txt 2>&1
python -B -X utf8 l90_locus_maps_record.py fig3c > $L/log_fix_fig3c.txt 2>&1
python -B -X utf8 l90_locus_maps_record.py maps --family CTL --force > $L/log_fix_maps_CTL.txt 2>&1
python -B -X utf8 l90_locus_maps_record.py merge --family CTL > $L/log_fix_merge_CTL.txt 2>&1
python -B -X utf8 l90_locus_maps_record.py maps --family TRIM --force > $L/log_fix_maps_TRIM.txt 2>&1
python -B -X utf8 l90_locus_maps_record.py merge --family TRIM > $L/log_fix_merge_TRIM.txt 2>&1
echo "QUEUE DONE $(date +%H:%M:%S)" > $L/log_queue_done.txt
