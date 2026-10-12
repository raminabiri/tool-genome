#!/usr/bin/env bash
# Rebuild Bakta circular genome maps (svg + png) from the kept .json files.
# Offline; ~7 s per genome. Output goes to a separate folder so annotation
# files (including Bakta's own .log) are never overwritten.
#
# Usage:
#   scripts/rebuild_genome_maps.sh GENOME_ID [GENOME_ID ...]
#   scripts/rebuild_genome_maps.sh --list ids.txt
#   scripts/rebuild_genome_maps.sh --all [JOBS]      (default JOBS=4)
#
# Env: PROJECT (default helicobacter_pylori), OUT (default projects/$PROJECT/figures/genome_maps)
set -euo pipefail

ROOT="$(cd "$(dirname "$0")/.." && pwd)"
PROJECT="${PROJECT:-helicobacter_pylori}"
ANN="$ROOT/projects/$PROJECT/output/annotation"
OUT="${OUT:-$ROOT/projects/$PROJECT/figures/genome_maps}"
CONDA="${CONDA_EXE:-$HOME/miniforge3/bin/conda}"

plot_one() {
    local id="$1"
    local json="$ANN/$id/genome_$id.json"
    if [[ ! -f "$json" ]]; then
        echo "SKIP $id: no $json" >&2
        return 0
    fi
    "$CONDA" run -n genomepipe_tools bakta_plot --force \
        --output "$OUT/$id" --prefix "genome_$id" "$json" >/dev/null 2>&1 \
        && echo "OK   $id" || echo "FAIL $id" >&2
}
export -f plot_one
export ANN OUT CONDA

mkdir -p "$OUT"
case "${1:-}" in
    "")     sed -n '2,12p' "$0"; exit 1 ;;
    --list) grep -v '^\s*$' "$2" | while read -r id; do plot_one "$id"; done ;;
    --all)  ls "$ANN" | grep -E '^GC[AF]_' | xargs -P "${2:-4}" -I{} bash -c 'plot_one "$@"' _ {} ;;
    *)      for id in "$@"; do plot_one "$id"; done ;;
esac
echo "Maps in: $OUT"
