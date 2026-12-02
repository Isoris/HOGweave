#!/bin/bash
# L78 B1 (v2: per-sequence FASTAs on WSL-native disk $HOME/l78_mp_tmp, deleted after the genome): miniprot of the L78 query set against ONE genome, one sequence at a time (never a whole-genome index).
# usage: bash b02_miniprot_genome.sh <label> <genome.fa (WSL path)> [min_len=50000]
# Streaming split -> D:/.../miniprot/<label>/seq/<name>.fa (sequences < min_len skipped), then per sequence:
#   nice -n 19 miniprot -t1 --gff -p 0.3 --outs=0.3 -N 100 <seq.fa> queries_L78.faa  (index built in memory per sequence)
# Windows free memory gate (>= 700 MB at launch, re-check every 2 min up to 30 min; kill if < 250 MB). Resumable (.done files).
set -u
LABEL=$1; GEN=$2; MINLEN=${3:-50000}
BASE=/mnt/d/_WL_GFC_SD_closure_2026-11-29_data/L78_2026-12-02/miniprot
Q=$BASE/queries_L78.faa
OUTG=$BASE/$LABEL
LOG=/mnt/f/data/_WL_GFC_SD_closure_2026-11-29/L78_cafe5_miniprot_declared_reasons/logs/b02_miniprot_$LABEL.log
MP=~/mambaforge/envs/genespace/bin/miniprot
PS=/mnt/c/Windows/System32/WindowsPowerShell/v1.0/powershell.exe
winfree() { W=/mnt/d/_WL_GFC_SD_closure_2026-11-29_data/L78_2026-12-02/winfree.txt; [ -f "$W" ] && [ $(( $(date +%s) - $(stat -c %Y "$W") )) -lt 180 ] && tr -dc '0-9' < "$W"; }  # file written by code/w00_winfree_writer.ps1 (Windows side); stale -> empty
SEQ=$HOME/l78_mp_tmp/$LABEL; mkdir -p "$SEQ" "$OUTG/gff"
echo "$(date +%F_%T) start $LABEL $GEN minlen=$MINLEN miniprot=$($MP --version)" >> "$LOG"
if [ ! -f "$SEQ/.split.done" ]; then
  nice -n 19 awk -v d="$SEQ" -v m="$MINLEN" '
    function flush() { if (f != "") { close(f); if (L < m) { system("rm -f \"" f "\""); skipped++ ; skL += L} else { kept++; print n "\t" L >> (d "/lengths.tsv") } } }
    /^>/ { flush(); n = substr($1, 2); gsub(/[^A-Za-z0-9._-]/, "_", n); f = d "/" n ".fa"; L = 0; print $0 > f; next }
    { L += length($0); print $0 > f }
    END { flush(); print "kept", kept, "skipped", skipped, "skipped_bp", skL > (d "/split_summary.txt") }' "$GEN"
  touch "$SEQ/.split.done"
  echo "$(date +%F_%T) split done: $(cat $SEQ/split_summary.txt)" >> "$LOG"
fi
for fa in $(ls -S "$SEQ"/*.fa 2>/dev/null); do
  n=$(basename "$fa" .fa)
  [ -f "$OUTG/gff/$n.done" ] && continue
  [ -f "$BASE/STOP" ] && { echo "$(date +%F_%T) STOP file" >> "$LOG"; exit 3; }
  waited=0
  while :; do f=$(winfree); [ -n "$f" ] && [ "$f" -ge 700 ] && break
    [ $waited -ge 1800 ] && break; sleep 120; waited=$((waited+120)); done
  if [ -z "$f" ] || [ "$f" -lt 700 ]; then echo "$(date +%F_%T) $LABEL $n WAITING FOR MEMORY (free=$f)" >> "$LOG"; exit 2; fi
  t0=$(date +%s)
  nice -n 19 /usr/bin/time -v "$MP" -t1 --gff -p 0.3 --outs=0.3 -N 100 "$fa" "$Q" > "$OUTG/gff/$n.gff" 2> "$OUTG/gff/$n.err" &
  pid=$!; killed=0
  while kill -0 $pid 2>/dev/null; do
    sleep 20
    f=$(winfree)
    if [ -n "$f" ] && [ "$f" -lt 250 ]; then pkill -P $pid 2>/dev/null; kill $pid 2>/dev/null; killed=1; fi
  done
  wait $pid; rc=$?
  rss=$(grep -m1 "Maximum resident" "$OUTG/gff/$n.err" | awk '{print $NF}')
  echo "$(date +%F_%T) $LABEL $n rc=$rc killed=$killed sec=$(( $(date +%s)-t0 )) maxRSS_kB=$rss free_end=${f}MB" >> "$LOG"
  if [ $killed -eq 1 ]; then echo "$(date +%F_%T) KILLED (Windows free < 250 MB); stop" >> "$LOG"; exit 4; fi
  [ $rc -eq 0 ] && touch "$OUTG/gff/$n.done"
done
cat "$OUTG"/gff/*.gff > "$OUTG/$LABEL.all.gff"
echo "$(date +%F_%T) finished $LABEL" >> "$LOG"
cp "$SEQ"/lengths.tsv "$SEQ"/split_summary.txt "$OUTG"/ 2>/dev/null
rm -f "$SEQ"/*.fa
