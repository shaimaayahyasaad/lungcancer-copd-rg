#!/usr/bin/env bash
# =============================================================================
# 11_admixture.sh - population structure, part 2: ADMIXTURE K = 2..6 (Methods 2.9)
# 5-fold cross-validation, seed 42, on the LD-pruned genotypes from 10_popgen_pca.sh.
# The lowest cross-validation error indicates the best-supported K. Several hours.
# =============================================================================
set -euo pipefail
source "$(dirname "$0")/../config.sh"
use_env "$ENV_POPGEN"
test -s data/popgen/pruned.bed || { echo "Run scripts/10_popgen_pca.sh first" >&2; exit 1; }
cd results/popgen/admixture
for K in 2 3 4 5 6; do
  if [ -s "pruned.${K}.Q" ]; then log "K=$K already done"; continue; fi
  log "K=$K: running"
  admixture --cv -j"$THREADS" -s 42 ../../../data/popgen/pruned.bed "$K" > "admixture_K${K}.log" 2>&1
  grep "CV error" "admixture_K${K}.log"
done
grep -h "CV error" admixture_K*.log | sort -t= -k2 -n > cv_errors.txt
echo "Cross-validation errors (lowest = best-supported K):"; cat cv_errors.txt
