#!/usr/bin/env bash
# =============================================================================
# 05_genetic_correlation.sh - genetic correlations (Methods 2.5)
# ldsc.py --rg compares the first trait with each of the others. gcov_int estimates the
# sample-overlap term (FinnGen endpoints share controls); rg is corrected for it.
# Note: --rg does not use the two-step estimator (--h2 does), so the h2 values inside
# these logs differ slightly from 04_heritability.sh.
# =============================================================================
set -euo pipefail
source "$(dirname "$0")/../config.sh"
use_env "$ENV_LDSC"
m() { echo "munged/$1.harm.sumstats.gz"; }
run() {
  local name=$1; shift
  local files; files=$(for t in "$@"; do m "$t"; done | paste -sd, -)
  python "$LDSC_DIR/ldsc.py" --rg "$files" $LD --out "results/$name" > /dev/null
  echo "=== $name ==="; sed -n '/Summary of Genetic Correlation Results/,/^$/p' "results/$name.log"
}
run rg_lungca_vs_all   C3_BRONCHUS_LUNG_WIDE J10_COPD SMOKING_DEPEND
run rg_nsclc_copd      C3_LUNG_NONSMALL_WIDE J10_COPD
run rg_copd_smoking    J10_COPD SMOKING_DEPEND
run rg_lungca_vs_gscan C3_BRONCHUS_LUNG_WIDE GSCAN_SmkInit GSCAN_CigDay
run rg_copd_vs_gscan   J10_COPD GSCAN_SmkInit GSCAN_CigDay
