#!/usr/bin/env bash
# ADMIXTURE K = 2..6 with 5-fold cross-validation on the LD-pruned 1000 Genomes genotypes.
# Run from the project root inside the popgen conda environment, after scripts/10_popgen_pca.sh:
#   bash scripts/11_admixture.sh 2>&1 | tee logs/11_admixture.log
set -euo pipefail
cd "$(dirname "$0")/.."
test -s data/popgen/pruned.bed || { echo "ERROR: run scripts/10_popgen_pca.sh first" >&2; exit 1; }
mkdir -p results/popgen/admixture
cd results/popgen/admixture
for K in 2 3 4 5 6; do
  if [ -s "pruned.${K}.Q" ]; then echo "K=$K already done, skipping"; continue; fi
  echo "K=$K: running ($(date +%H:%M))"
  admixture --cv -j2 -s 42 ../../../data/popgen/pruned.bed "$K" > "admixture_K${K}.log" 2>&1
  grep "CV error" "admixture_K${K}.log"
done
grep -h "CV error" admixture_K*.log | sort -t= -k2 -n > cv_errors.txt
echo "Cross-validation errors (lowest = best-supported K):"
cat cv_errors.txt
echo "Finished $(date)"
