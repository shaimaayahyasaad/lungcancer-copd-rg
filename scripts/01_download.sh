#!/usr/bin/env bash
# Download FinnGen DF13 summary statistics (public, no application needed).
set -euo pipefail
cd "$(dirname "$0")/.."
avail_kb=$(df -Pk "$HOME" | awk 'NR==2{print $4}')
if [ "$avail_kb" -lt $((8*1024*1024)) ]; then
  echo "ERROR: not enough disk space; need ~8 GB." >&2; exit 1
fi
echo "Free space: $((avail_kb/1024/1024)) GB - OK"
OUT=data/finngen
BASE=https://finngen-public-data-r13.storage.googleapis.com/summary_stats
ENDPOINTS="C3_BRONCHUS_LUNG_WIDE C3_LUNG_NONSMALL_WIDE J10_COPD SMOKING_DEPEND"
mkdir -p "$OUT" results
curl -fsSL -o "$OUT/finngen_R13_manifest.tsv" "$BASE/finngen_R13_manifest.tsv"
for t in $ENDPOINTS; do
  f="$OUT/finngen_R13_${t}.gz"
  if [ -f "$f" ] && gzip -t "$f" 2>/dev/null; then
    echo "$t: already downloaded, skipping"; continue
  fi
  echo "$t: downloading..."
  curl -fSL --retry 5 --retry-delay 10 -C - -o "$f" "$BASE/finngen_R13_${t}.gz"
  gzip -t "$f" && echo "$t: complete and intact"
done
echo -e "phenocode\tnum_cases\tnum_controls" > results/finngen_R13_endpoints.tsv
for t in $ENDPOINTS; do
  grep -w "^$t" "$OUT/finngen_R13_manifest.tsv" | cut -f1,4,5 >> results/finngen_R13_endpoints.tsv
done
echo "Done."
