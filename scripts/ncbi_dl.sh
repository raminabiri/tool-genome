#!/usr/bin/env bash
# Usage: ncbi_dl.sh "TAXON" OUTDIR [HH:MM]
set -uo pipefail
TAXON="$1"; OUT="$2"; DL_TIME="${3:-06:55}"; BATCH=50

NOW=$(date +%s)
DEADLINE=$(date -d "today $DL_TIME" +%s)
(( DEADLINE <= NOW )) && DEADLINE=$(date -d "tomorrow $DL_TIME" +%s)
left(){ echo $(( DEADLINE - $(date +%s) )); }
echo "[$(date)] $TAXON -> $OUT | stop at: $(date -d @$DEADLINE)"

mkdir -p "$OUT"/{reference,complete,contig,scaffold,_meta,_tmp}
META="$OUT/_meta"; TMP="$OUT/_tmp"; rm -rf "$TMP"/*

# 1) Metadata (only once)
if [[ ! -s "$META/all.tsv" ]]; then
  echo "[$(date)] fetching metadata..."
  timeout "$(left)" datasets summary genome taxon "$TAXON" --as-json-lines \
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
  echo "  $c: $(wc -l < "$META/$c.acc")"
done

# 3) Download in order
for c in reference complete contig scaffold; do
  comm -23 "$META/$c.acc" <(ls "$OUT/$c" | sed -n 's/\.fna$//p' | sort -u) > "$TMP/$c.todo"
  echo "[$(date)] $c: $(wc -l < "$TMP/$c.todo") remaining"
  split -l $BATCH -d -a 6 "$TMP/$c.todo" "$TMP/${c}_b_"
  for b in "$TMP/${c}_b_"*; do
    [[ -e "$b" ]] || continue
    t=$(left); (( t < 30 )) && { echo "[$(date)] DEADLINE reached. Stopped."; exit 0; }
    rm -rf "$TMP/x" "$TMP/b.zip"
    timeout "$t" datasets download genome accession --inputfile "$b" \
      --include genome --filename "$TMP/b.zip" --no-progressbar
    rc=$?
    (( rc == 124 )) && { echo "[$(date)] DEADLINE reached during download. Stopped."; exit 0; }
    if (( rc == 0 )) && unzip -q -o "$TMP/b.zip" -d "$TMP/x"; then
      for f in "$TMP"/x/ncbi_dataset/data/GC*/*.fna; do
        [[ -e "$f" ]] && mv "$f" "$OUT/$c/$(basename "$(dirname "$f")").fna"
      done
    else
      cat "$b" >> "$META/failed.acc"
    fi
    rm -f "$b"
    echo "[$(date)] $c: $(ls "$OUT/$c" | wc -l) done"
  done
done
echo "[$(date)] ALL FINISHED."
