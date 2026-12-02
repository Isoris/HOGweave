#!/bin/bash
# L78 A3 v3: CAFE5 with bounded memory. Full runs peaked at 1.1-1.3 GB RSS in the p-value / reconstruction phase (75 kB per family) and
# one was killed by the Windows-free guard (base_t2_17, 06:14). Procedure per run:
#  1. lambda: if the runlist gives LAMBDA=<value> use it; else run cafe5 on ALL families of the input and stop it as soon as
#     Base_results.txt is written (= end of the likelihood optimisation, before p-values); lambda and -lnL are taken from that file.
#  2. p-values / branch P / reconstruction: cafe5 -l <lambda> on chunks of CH families (same tree; uniform root distribution, so with
#     lambda fixed every family is independent of the others); outputs merged (family_results, branch_probabilities, change, count,
#     clade results summed, asr trees concatenated). BH is done later over the merged table (a04), never per chunk.
# usage: bash a02c_cafe_chunked.sh <runlist>   ; line: run_id<TAB>-i <counts> -t <tree> [extra cafe args]<TAB>[LAMBDA=x]
# gates: Windows free (winfree.txt) >= 700 MB and WSL available >= 1500 MB before every cafe5 start; kill if Windows free < 250 MB
IN=/mnt/d/_WL_GFC_SD_closure_2026-11-29_data/L78_2026-12-02/cafe_inputs
OUT=/mnt/d/_WL_GFC_SD_closure_2026-11-29_data/L78_2026-12-02/cafe
TMP=$HOME/l78_cafe_tmp
LOG=/mnt/f/data/_WL_GFC_SD_closure_2026-11-29/L78_cafe5_miniprot_declared_reasons/logs/a02_cafe_runs.log
CAFE=~/mambaforge/envs/l78_cafe/bin/cafe5
CH=${CH:-3000}
winfree() { W=/mnt/d/_WL_GFC_SD_closure_2026-11-29_data/L78_2026-12-02/winfree.txt; [ -f "$W" ] && [ $(( $(date +%s) - $(stat -c %Y "$W") )) -lt 180 ] && tr -dc '0-9' < "$W"; }
gate() {  # $1 = label ; returns 1 if memory never opened within 30 min
  local waited=0
  while :; do f=$(winfree); wa=$(free -m | awk '/^Mem:/{print $7}')
    [ -n "$f" ] && [ "$f" -ge 700 ] && [ "$wa" -ge 1500 ] && return 0
    [ $waited -ge 1800 ] && { echo "$(date +%F_%T) $1 WAITING FOR MEMORY (win free=$f MB, wsl avail=$wa MB after 30 min)" >> "$LOG"; return 1; }
    sleep 120; waited=$((waited+120)); done
}
runwatch() {  # $1 outdir, $2 stop-when-file (or ""), rest = cafe args ; sets RC, KILLED
  local od=$1 stopf=$2; shift 2
  mkdir -p "$od"
  ( cd "$IN" && exec nice -n 19 /usr/bin/time -v "$CAFE" "$@" -c 1 -o "$od" ) > "$od/stdout.txt" 2> "$od/stderr.txt" &
  local pid=$!; KILLED=0; STOPPED=0
  while kill -0 $pid 2>/dev/null; do
    sleep 20
    if [ -n "$stopf" ] && [ -s "$od/$stopf" ]; then pkill -P $pid 2>/dev/null; kill $pid 2>/dev/null; STOPPED=1; fi
    f=$(winfree)
    if [ -n "$f" ] && [ "$f" -lt 250 ]; then pkill -P $pid 2>/dev/null; kill $pid 2>/dev/null; KILLED=1; fi
  done
  wait $pid; RC=$?
}
while IFS=$'\t' read -r rid args lamspec; do
  [ -z "$rid" ] && continue
  case "$rid" in \#*) continue;; esac
  [ -f "$OUT/STOP" ] && { echo "$(date +%F_%T) STOP file: stop before $rid" >> "$LOG"; break; }
  [ -f "$OUT/$rid/.done" ] && { echo "$(date +%F_%T) skip $rid (done)" >> "$LOG"; continue; }
  mkdir -p "$OUT/$rid" "$TMP/$rid"
  t0=$(date +%s)
  infile=$(echo "$args" | sed -n 's/.*-i \([^ ]*\).*/\1/p'); rest=$(echo "$args" | sed 's/-i [^ ]*//')
  # ---- 1. lambda
  ESTONLY=0; [ "$lamspec" = "ESTONLY" ] && { ESTONLY=1; lamspec=""; }
  lam=${lamspec#LAMBDA=}
  if [ -z "$lam" ] && [ -s "$OUT/$rid/lambda_estimate/Base_results.txt" ]; then lam=$(awk '/^Lambda:/{print $2}' "$OUT/$rid/lambda_estimate/Base_results.txt"); fi
  if [ -z "$lam" ]; then
    M=Base; case "$args" in *"-k "*) M=Gamma;; esac
    att=0; gok=1
    while [ $att -lt 3 ]; do
      att=$((att+1))
      gate "$rid lambda" || { gok=0; break; }
      echo "$(date +%F_%T) start $rid lambda estimation (all families) attempt $att free=${f}MB wsl_avail=${wa}MB args: $args" >> "$LOG"
      rm -rf "$TMP/$rid/lambda_estimate"
      runwatch "$TMP/$rid/lambda_estimate" "${M}_results.txt" $args
      [ $KILLED -eq 0 ] && break
      echo "$(date +%F_%T) $rid lambda estimation attempt $att killed by the guard" >> "$LOG"
    done
    [ $gok -eq 0 ] && break
    sleep 2
    mkdir -p "$OUT/$rid/lambda_estimate"; cp "$TMP/$rid/lambda_estimate"/*_results.txt "$TMP/$rid/lambda_estimate"/stdout.txt "$TMP/$rid/lambda_estimate"/stderr.txt "$OUT/$rid/lambda_estimate/" 2>/dev/null
    echo "$(date +%F_%T) $rid lambda estimation ended rc=$RC killed=$KILLED stopped_at_results=$STOPPED sec=$(( $(date +%s)-t0 ))" >> "$LOG"
    [ $KILLED -eq 1 ] && break
    lam=$(awk '/^Lambda:/{print $2}' "$OUT/$rid/lambda_estimate/${M}_results.txt" 2>/dev/null)
    [ -z "$lam" ] && { echo "$(date +%F_%T) $rid NO LAMBDA in results; stop" >> "$LOG"; break; }
  fi
  echo "$(date +%F_%T) $rid lambda=$lam" >> "$LOG"
  if [ $ESTONLY -eq 1 ]; then  # estimation only (error model / gamma sensitivity): parameters + likelihood, no per-family tables
    cp "$OUT/$rid/lambda_estimate"/* "$OUT/$rid/" 2>/dev/null; rm -rf "$TMP/$rid"; touch "$OUT/$rid/.done" "$OUT/$rid/.estimation_only"
    echo "$(date +%F_%T) end $rid (estimation only) sec=$(( $(date +%s)-t0 ))" >> "$LOG"; continue
  fi
  # ---- 2. chunks with fixed lambda
  cd "$TMP/$rid"; rm -f chunk_*.tsv
  head -1 "$IN/$infile" > header.tsv
  tail -n +2 "$IN/$infile" | split -l $CH -d -a 2 - body_
  for b in body_*; do n=${b#body_}; cat header.tsv "$b" > "$IN/.l78_${rid}_chunk_$n.tsv"; rm "$b"; done
  ok=1
  for c in $(ls "$IN"/.l78_${rid}_chunk_*.tsv | sort); do
    n=$(basename "$c" .tsv); n=${n##*_}
    [ -f "$TMP/$rid/c$n/.ok" ] && continue
    att=0; gok=1
    while [ $att -lt 3 ]; do   # a chunk killed by the Windows-free guard is retried after the gate opens (max 3 attempts)
      att=$((att+1))
      gate "$rid chunk $n" || { gok=0; break; }
      echo "$(date +%F_%T) start $rid chunk $n attempt $att free=${f}MB wsl_avail=${wa}MB" >> "$LOG"
      tc=$(date +%s)
      runwatch "$TMP/$rid/c$n" "" -i $(basename "$c") $rest -l "$lam"
      rss=$(grep -m1 "Maximum resident" "$TMP/$rid/c$n/stderr.txt" | awk '{print $NF}')
      echo "$(date +%F_%T) end $rid chunk $n attempt $att rc=$RC killed=$KILLED sec=$(( $(date +%s)-tc )) maxRSS_kB=$rss" >> "$LOG"
      [ $KILLED -eq 0 ] && break
    done
    [ $gok -eq 0 ] && { ok=0; break; }
    [ $KILLED -eq 1 ] && { ok=0; break; }
    [ $RC -eq 0 ] && touch "$TMP/$rid/c$n/.ok" || { ok=0; break; }
  done
  [ $ok -eq 0 ] && { echo "$(date +%F_%T) $rid incomplete; stop" >> "$LOG"; break; }
  # ---- 3. merge
  M=Base; [ -f "$TMP/$rid/c00/Gamma_family_results.txt" ] && M=Gamma
  first=1; tot_in=0; tot_out=0; lnl=0
  for d in $(ls -d "$TMP/$rid"/c?? | sort); do
    for f in ${M}_family_results.txt ${M}_branch_probabilities.tab ${M}_change.tab ${M}_count.tab; do
      if [ $first -eq 1 ]; then cp "$d/$f" "$OUT/$rid/$f"; else tail -n +2 "$d/$f" >> "$OUT/$rid/$f"; fi
    done
    if [ $first -eq 1 ]; then grep -v "^END;" "$d/${M}_asr.tre" > "$OUT/$rid/${M}_asr.tre"; else grep "^ *TREE " "$d/${M}_asr.tre" >> "$OUT/$rid/${M}_asr.tre"; fi
    a=$(sed -n 's/.*present at the root from: \([0-9]*\) to \([0-9]*\).*/\1 \2/p' "$d/stdout.txt")
    tot_in=$((tot_in + ${a% *})); tot_out=$((tot_out + ${a#* }))
    lnl=$(awk -v s="$lnl" '/Final Likelihood/{print s + $NF}' "$d/${M}_results.txt")
    first=0
  done
  echo "END;" >> "$OUT/$rid/${M}_asr.tre"
  awk -F'\t' 'FNR==1{next} {inc[$1]+=$2; dec[$1]+=$3} END{print "#Taxon_ID\tIncrease\tDecrease"; for(k in inc) print k "\t" inc[k] "\t" dec[k]}' "$TMP/$rid"/c??/${M}_clade_results.txt > "$OUT/$rid/${M}_clade_results.txt"
  est="$OUT/$rid/lambda_estimate/${M}_results.txt"
  { echo "Model $M Final Likelihood (-lnL): $lnl"; echo "Lambda: $lam"
    [ -f "$est" ] && grep -v "Final Likelihood\|^Lambda:" "$est" | sed 's/^/estimation run: /'
    [ -f "$est" ] && grep "Final Likelihood" "$est" | sed 's/^/estimation run (all families together): /'
    echo "note: -lnL above = sum over $(ls -d $TMP/$rid/c?? | wc -l) chunks of $CH families with lambda fixed"
    grep -h "Epsilon\|Alpha" "$TMP/$rid"/c00/${M}_results.txt 2>/dev/null; } > "$OUT/$rid/${M}_results.txt"
  { echo; echo "Command line: $CAFE $args -c 1 -o (chunked, lambda $lam)"; echo
    echo "Filtering families not present at the root from: $tot_in to $tot_out"; } > "$OUT/$rid/stdout.txt"
  cat "$TMP/$rid"/c??/stderr.txt > "$OUT/$rid/stderr.txt"
  rm -f "$IN"/.l78_${rid}_chunk_*.tsv; rm -rf "$TMP/$rid"
  touch "$OUT/$rid/.done"
  echo "$(date +%F_%T) end $rid (chunked) sec=$(( $(date +%s)-t0 )) families_in=$tot_in after_root_filter=$tot_out" >> "$LOG"
done < "$1"
echo "$(date +%F_%T) runlist $1 finished (a02c)" >> "$LOG"
