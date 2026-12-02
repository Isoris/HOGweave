#!/bin/bash
# L78 A3: CAFE5 runs, sequential, ONE process, single thread (-c 1), nice 19, Windows-free-memory gate.
# usage: bash a02_cafe_runs.sh <runlist file>   ; each line: run_id<TAB>cafe arguments (inputs relative to $IN)
# a run whose outdir holds *_results.txt is skipped (resumable). STOP file in $OUT stops before the next run.
IN=/mnt/d/_WL_GFC_SD_closure_2026-11-29_data/L78_2026-12-02/cafe_inputs
OUT=/mnt/d/_WL_GFC_SD_closure_2026-11-29_data/L78_2026-12-02/cafe
LOG=/mnt/f/data/_WL_GFC_SD_closure_2026-11-29/L78_cafe5_miniprot_declared_reasons/logs/a02_cafe_runs.log
CAFE=~/mambaforge/envs/l78_cafe/bin/cafe5
PS=/mnt/c/Windows/System32/WindowsPowerShell/v1.0/powershell.exe
mkdir -p "$OUT"
winfree() { W=/mnt/d/_WL_GFC_SD_closure_2026-11-29_data/L78_2026-12-02/winfree.txt; [ -f "$W" ] && [ $(( $(date +%s) - $(stat -c %Y "$W") )) -lt 180 ] && tr -dc '0-9' < "$W"; }  # file written by code/w00_winfree_writer.ps1 (Windows side); stale -> empty
while IFS=$'\t' read -r rid args; do
  [ -z "$rid" ] && continue
  case "$rid" in \#*) continue;; esac
  [ -f "$OUT/STOP" ] && { echo "$(date +%F_%T) STOP file: stop before $rid" >> "$LOG"; break; }
  if [ -f "$OUT/$rid/.done" ]; then echo "$(date +%F_%T) skip $rid (done)" >> "$LOG"; continue; fi
  # gate: >= 700 MB Windows free, re-check every 2 min up to 30 min
  waited=0
  while :; do f=$(winfree); [ -n "$f" ] && [ "$f" -ge 700 ] && break
    [ $waited -ge 1800 ] && break; sleep 120; waited=$((waited+120)); done
  if [ -z "$f" ] || [ "$f" -lt 700 ]; then echo "$(date +%F_%T) $rid WAITING FOR MEMORY (free=$f MB after 30 min); stop" >> "$LOG"; break; fi
  mkdir -p "$OUT/$rid"
  echo "$(date +%F_%T) start $rid free=${f}MB args: $args" >> "$LOG"
  t0=$(date +%s)
  TB=""; [ -x /usr/bin/time ] && TB="/usr/bin/time -v"
  ( cd "$IN" && exec nice -n 19 $TB "$CAFE" $args -c 1 -o "$OUT/$rid" ) > "$OUT/$rid/stdout.txt" 2> "$OUT/$rid/stderr.txt" &
  pid=$!
  killed=0
  while kill -0 $pid 2>/dev/null; do
    sleep 60
    f=$(winfree)
    if [ -n "$f" ] && [ "$f" -lt 250 ]; then pkill -P $pid; kill $pid 2>/dev/null; killed=1
      echo "$(date +%F_%T) KILLED $rid: Windows free $f MB < 250" >> "$LOG"; fi
  done
  wait $pid; rc=$?
  rss=$(grep -m1 "Maximum resident" "$OUT/$rid/stderr.txt" | awk '{print $NF}')
  echo "$(date +%F_%T) end $rid rc=$rc killed=$killed sec=$(( $(date +%s)-t0 )) maxRSS_kB=$rss" >> "$LOG"
  [ $rc -eq 0 ] && [ $killed -eq 0 ] && touch "$OUT/$rid/.done"
  [ $killed -eq 1 ] && break
done < "$1"
echo "$(date +%F_%T) runlist $1 finished" >> "$LOG"
