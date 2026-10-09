#!/usr/bin/env bash
# Munge GSCAN 2022 EUR smoking GWAS. BETA refers to EFFECT_ALLELE, so A1=EFFECT_ALLELE.
set -euo pipefail
cd "$(dirname "$0")/.."
: "${LDSC_DIR:?Run 'source env/setup.sh' first}"
for t in SmkInit CigDay; do
  [ -f "munged/GSCAN_$t.sumstats.gz" ] && { echo "$t: already munged"; continue; }
  echo "GSCAN $t: munging"
  python "$LDSC_DIR/munge_sumstats.py" \
    --sumstats "data/gscan/GSCAN_${t}_2022_GWAS_SUMMARY_STATS_EUR.txt.gz" \
    --out "munged/GSCAN_$t" --snp RSID --a1 EFFECT_ALLELE --a2 OTHER_ALLELE \
    --p P --signed-sumstats BETA,0 --frq AF_1000G --N-col N > /dev/null
  echo "GSCAN $t: done"
done
