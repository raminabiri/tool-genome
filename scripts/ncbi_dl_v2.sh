#!/usr/bin/env bash
# Usage: ncbi_dl_v2.sh "TAXON" OUTDIR [HH:MM]
set -uo pipefail
TAXON="$1"; OUT="$2"; DL_TIME="${3:-06:55}"; BATCH=20
API=(); [[ -n "${NCBI_API_KEY:-}" ]] && API=(--api-key "$NCBI_API_KEY")

NOW=$(date +%s)
DEADLINE=$(date -d "today $DL_TIME" +%s)
(( DEADLINE <= NOW )) && DEADLINE=$(date -d "tomorrow $DL_TIME" +%s)
left(){ echo $(( DEADLINE - $(date +%s) )); }
stop(){ echo "[$(date)] DEADLINE reached. Stopped."; exit 0; }
echo "[$(date)] $TAXON -> $OUT | stop at: $(date -d @$DEADLINE) | api key: ${NCBI_API_KEY:+yes}"

mkdir -p "$OUT"/{reference,complete,contig,scaffold,_meta,_tmp}
META="$OUT/_meta"; TMP="$OUT/_tmp"; rm -rf "$TMP"/*; rm -f "$META/failed.acc"

# download + verify zip: dl ZIP <accession | --inputfile FILE>
dl(){ local z="$1"; shift; local t; t=$(left); (( t < 30 )) && return 124
  rm -f "$z"
  timeout "$t" datasets download genome accession "$@" "${API[@]}" \
    --include genome --filename "$z" --no-progressbar < /dev/null
  local rc=$?; (( rc == 124 )) && return 124; (( rc == 0 )) || return 1
  unzip -tq "$z" > /dev/null 2>&1; }
extract(){ rm -rf "$TMP/x"; unzip -q -o "$1" -d "$TMP/x" || return 1
  for f in "$TMP"/x/ncbi_dataset/data/GC*/*.fna; do
    [[ -e "$f" ]] && mv "$f" "$OUT/$2/$(basename "$(dirname "$f")").fna"
  done; }

# 1) Metadata (only once)
if [[ ! -s "$META/all.tsv" ]]; then
  echo "[$(date)] fetching metadata..."
  timeout "$(left)" datasets summary genome taxon "$TAXON" "${API[@]}" --as-json-lines \
  | dataformat tsv genome --fields accession,assminfo-paired-assm-accession,assminfo-level,assminfo-refseq-category,organism-name,assminfo-name \
  > "$META/all.tsv.part" && mv "$META/all.tsv.part" "$META/all.tsv" \
  || { echo "metadata failed"; exit 1; }
fi

# 2) Classify + dedupe GCA/GCF
rm -f "$META"/{reference,complete,contig,scaffold}.acc
awk -F'\t' -v M="$META" '
NR==FNR { if (FNR>1 && $1~/^GCF_/ && $2!="") p[$2]=1; next }
FNR==1 { next }
{ if ($1~/^GCA_/ && ($1 in p)) next
  c = ($4 ~ /reference genome/) ? "reference" :
      ($3=="Complete Genome" || $3=="Chromosome") ? "complete" :
      ($3=="Contig") ? "contig" : ($3=="Scaffold") ? "scaffold" : ""
  if (c!="") print $1 >> (M "/" c ".acc") }' "$META/all.tsv" "$META/all.tsv"
for c in reference complete contig scaffold; do
  [[ -f "$META/$c.acc" ]] && sort -u -o "$META/$c.acc" "$META/$c.acc" || touch "$META/$c.acc"
  echo "  $c: $(wc -l < "$META/$c.acc") total, $(ls "$OUT/$c" | grep -c '\.fna$') already downloaded"
done

# 3) Download in order, with retries + per-accession fallback
for c in reference complete contig scaffold; do
  comm -23 "$META/$c.acc" <(ls "$OUT/$c" | sed -n 's/\.fna$//p' | sort -u) > "$TMP/$c.todo"
  echo "[$(date)] $c: $(wc -l < "$TMP/$c.todo") remaining"
  split -l $BATCH -d -a 6 "$TMP/$c.todo" "$TMP/${c}_b_"
  for b in "$TMP/${c}_b_"*; do
    [[ -e "$b" ]] || continue
    ok=0
    for try in 1 2 3; do
      dl "$TMP/b.zip" --inputfile "$b"; rc=$?
      (( rc == 124 )) && stop
      (( rc == 0 )) && { ok=1; break; }
      echo "  batch retry $try..."; sleep $(( try * 10 ))
    done
    if (( ok )) && extract "$TMP/b.zip" "$c"; then :; else
      echo "  batch failed -> one by one"
      while read -r a; do
        [[ -e "$OUT/$c/$a.fna" ]] && continue
        done1=0
        for try in 1 2; do
          dl "$TMP/a.zip" "$a"; rc=$?
          (( rc == 124 )) && stop
          (( rc == 0 )) && extract "$TMP/a.zip" "$c" && { done1=1; break; }
          sleep 5
        done
        (( done1 )) || echo "$a" >> "$META/failed.acc"
      done < "$b"
    fi
    rm -f "$b"
    echo "[$(date)] $c: $(ls "$OUT/$c" | grep -c '\.fna$') done"
  done
done
echo "[$(date)] ALL FINISHED. failed: $(cat "$META/failed.acc" 2>/dev/null | wc -l)"
