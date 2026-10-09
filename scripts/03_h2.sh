#!/usr/bin/env bash
# SNP heritability (observed scale) for each FinnGen endpoint, Pan-UKB EUR LD scores.
set -euo pipefail
cd "$(dirname "$0")/.."
: "${LDSC_DIR:?Run 'source env/setup.sh' first}"
LD="--ref-ld ref/UKBB.EUR.rsid --w-ld ref/UKBB.EUR.rsid"
for t in C3_BRONCHUS_LUNG_WIDE C3_LUNG_NONSMALL_WIDE J10_COPD SMOKING_DEPEND; do
  echo "=== $t ==="
  python "$LDSC_DIR/ldsc.py" --h2 "munged/$t.harm.sumstats.gz" $LD \
    --out "results/h2_$t" > /dev/null
  grep -E "SNPs remain|Total Observed|Lambda GC|Mean Chi|Intercept|Ratio" "results/h2_$t.log"
done
