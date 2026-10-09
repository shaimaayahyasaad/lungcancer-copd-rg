#!/usr/bin/env bash
# Genetic correlations between FinnGen DF13 endpoints, Pan-UKB EUR LD scores.
set -euo pipefail
cd "$(dirname "$0")/.."
: "${LDSC_DIR:?Run 'source env/setup.sh' first}"
LD="--ref-ld ref/UKBB.EUR.rsid --w-ld ref/UKBB.EUR.rsid"
M=munged
run() {
  python "$LDSC_DIR/ldsc.py" --rg "$2" $LD --out "results/$1" > /dev/null
  echo "=== $1 ==="
  sed -n '/Summary of Genetic Correlation Results/,/^$/p' "results/$1.log"
}
run rg_lungca_vs_all "$M/C3_BRONCHUS_LUNG_WIDE.harm.sumstats.gz,$M/J10_COPD.harm.sumstats.gz,$M/SMOKING_DEPEND.harm.sumstats.gz"
run rg_nsclc_copd "$M/C3_LUNG_NONSMALL_WIDE.harm.sumstats.gz,$M/J10_COPD.harm.sumstats.gz"
run rg_copd_smoking "$M/J10_COPD.harm.sumstats.gz,$M/SMOKING_DEPEND.harm.sumstats.gz"
run rg_lungca_vs_gscan "$M/C3_BRONCHUS_LUNG_WIDE.harm.sumstats.gz,$M/GSCAN_SmkInit.harm.sumstats.gz,$M/GSCAN_CigDay.harm.sumstats.gz"
run rg_copd_vs_gscan "$M/J10_COPD.harm.sumstats.gz,$M/GSCAN_SmkInit.harm.sumstats.gz,$M/GSCAN_CigDay.harm.sumstats.gz"
