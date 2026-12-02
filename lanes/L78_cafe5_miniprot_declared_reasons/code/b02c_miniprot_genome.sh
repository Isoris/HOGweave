#!/bin/bash
# L78 B1 v3: miniprot of the per-genome query set (queries_<label>.faa, b01b) against ONE genome, one sequence at a time.
# genome copied to WSL-native disk, indexed with samtools faidx (small memory); each sequence >= min_len extracted, aligned
# (nice 19, -t1, index built in memory for that sequence only), deleted. A sequence killed by the guard (Windows free < 250 MB) is
# retried after the memory gate opens again, up to 3 attempts; then the genome stops (exit 4).
# usage: bash b02c_miniprot_genome.sh <label> <genome.fa> [min_len=50000]
set -u
LABEL=$1; GEN=$2; MINLEN=${3:-50000}
BASE=/mnt/d/_WL_GFC_SD_closure_2026-11-29_data/L78_2026-12-02/miniprot
Q=$BASE/queries_$LABEL.faa
OUTG=$BASE/$LABEL; SEQ=$HOME/l78_mp_tmp/$LABEL
LOG=/mnt/f/data/_WL_GFC_SD_closure_2026-11-29/L78_cafe5_miniprot_declared_reasons/logs/b02_miniprot_$LABEL.log
MP=~/mambaforge/envs/genespace/bin/miniprot; ST=~/mambaforge/bin/samtools
winfree() { W=/mnt/d/_WL_GFC_SD_closure_2026-11-29_data/L78_2026-12-02/winfree.txt; [ -f "$W" ] && [ $(( $(date +%s) - $(stat -c %Y "$W") )) -lt 180 ] && tr -dc '0-9' < "$W"; }
gate() { local waited=0; while :; do f=$(winfree); wa=$(free -m | awk '/^Mem:/{print $7}')
  [ -n "$f" ] && [ "$f" -ge 700 ] && [ "$wa" -ge 1500 ] && return 0
  [ $waited -ge 1800 ] && { echo "$(date +%F_%T) $LABEL $1 WAITING FOR MEMORY (win $f, wsl $wa)" >> "$LOG"; return 1; }
  sleep 120; waited=$((waited+120)); done; }
mkdir -p "$SEQ" "$OUTG/gff"
[ -s "$Q" ] || { echo "$(date +%F_%T) $LABEL no query file $Q" >> "$LOG"; exit 5; }
echo "$(date +%F_%T) start(v3) $LABEL $GEN minlen=$MINLEN queries=$(grep -c '>' $Q) miniprot=$($MP --version)" >> "$LOG"
if [ ! -s "$SEQ/genome.fa.fai" ]; then
  t0=$(date +%s); nice -n 19 cp "$GEN" "$SEQ/genome.fa" && nice -n 19 $ST faidx "$SEQ/genome.fa"
  echo "$(date +%F_%T) copy+faidx sec=$(( $(date +%s)-t0 )) sequences=$(wc -l < $SEQ/genome.fa.fai) kept>=$MINLEN=$(awk -v m=$MINLEN '$2>=m' $SEQ/genome.fa.fai | wc -l)" >> "$LOG"
  awk -v m=$MINLEN '$2<m{n++; b+=$2} END{print "skipped", n+0, "sequences", b+0, "bp"}' "$SEQ/genome.fa.fai" > "$OUTG/skipped_short.txt"
  cut -f1,2 "$SEQ/genome.fa.fai" > "$OUTG/lengths.tsv"
fi
for n in $(sort -k2,2nr "$SEQ/genome.fa.fai" | awk -v m=$MINLEN '$2>=m{print $1}'); do
  safe=$(echo "$n" | tr -c 'A-Za-z0-9._\n-' '_')
  [ -f "$OUTG/gff/$safe.done" ] && continue
  [ -f "$BASE/STOP" ] && { echo "$(date +%F_%T) STOP file" >> "$LOG"; exit 3; }
  att=0
  while [ $att -lt 3 ]; do
    att=$((att+1))
    gate "$n" || exit 2
    $ST faidx "$SEQ/genome.fa" "$n" > "$SEQ/cur.fa"
    t0=$(date +%s)
    nice -n 19 /usr/bin/time -v "$MP" -t1 --gff -p 0.3 --outs=0.3 -N 100 "$SEQ/cur.fa" "$Q" > "$OUTG/gff/$safe.gff" 2> "$OUTG/gff/$safe.err" &
    pid=$!; killed=0
    while kill -0 $pid 2>/dev/null; do sleep 15; f=$(winfree)
      if [ -n "$f" ] && [ "$f" -lt 250 ]; then pkill -P $pid 2>/dev/null; kill $pid 2>/dev/null; killed=1; fi; done
    wait $pid; rc=$?
    rss=$(grep -m1 "Maximum resident" "$OUTG/gff/$safe.err" | awk '{print $NF}')
    echo "$(date +%F_%T) $LABEL $n attempt=$att rc=$rc killed=$killed sec=$(( $(date +%s)-t0 )) maxRSS_kB=$rss" >> "$LOG"
    [ $killed -eq 0 ] && break
  done
  [ $killed -eq 1 ] && { echo "$(date +%F_%T) $LABEL $n killed 3 times; stop" >> "$LOG"; exit 4; }
  [ $rc -eq 0 ] && touch "$OUTG/gff/$safe.done"
done
cat "$OUTG"/gff/*.gff > "$OUTG/$LABEL.all.gff"
rm -rf "$SEQ"
echo "$(date +%F_%T) finished $LABEL" >> "$LOG"
