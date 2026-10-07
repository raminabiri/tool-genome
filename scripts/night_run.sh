#!/usr/bin/env bash
# Usage: night_run.sh START STOP "folder:Taxon" ...
START="$1"; STOP="$2"; shift 2
S=$(date -d "today $START" +%s); (( S <= $(date +%s) )) && S=$(date -d "tomorrow $START" +%s)
echo "[$(date)] waiting until $(date -d @$S) | stop at $STOP"
sleep $(( S - $(date +%s) ))
for job in "$@"; do
  dir=${job%%:*}; tax=${job#*:}
  d=/data/1/genomepipe/projects/$dir/input/genomes; mkdir -p "$d"
  nohup /data/1/genomepipe/scripts/ncbi_dl_v2.sh "$tax" "$d" "$STOP" >> "$d/download.log" 2>&1 &
  echo "[$(date)] started: $tax (pid $!)"
done
wait
echo "[$(date)] all jobs ended"
