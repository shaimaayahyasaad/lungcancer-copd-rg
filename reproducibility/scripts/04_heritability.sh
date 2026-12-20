#!/usr/bin/env bash
# =============================================================================
# 04_heritability.sh - SNP heritability, observed scale (Methods 2.4)
# LD score regression, Pan-UKB EUR LD scores (genome-wide file, so --ref-ld/--w-ld),
# free intercept; LDSC uses its two-step estimator (chi2 cutoff 30) here.
# Gate before interpreting any rg: h2 Z > 4.
# =============================================================================
set -euo pipefail
source "$(dirname "$0")/../config.sh"
use_env "$ENV_LDSC"
for t in $ENDPOINTS GSCAN_SmkInit GSCAN_CigDay; do
  python "$LDSC_DIR/ldsc.py" --h2 "munged/$t.harm.sumstats.gz" $LD --out "results/h2_$t" > /dev/null
  echo "=== $t ==="
  grep -E "SNPs remain|Total Observed|Lambda GC|Mean Chi|Intercept|Ratio" "results/h2_$t.log"
  awk '/Total Observed/{gsub(/[()]/,""); printf "  h2 Z = %.1f\n", $5/$6}' "results/h2_$t.log"
done
