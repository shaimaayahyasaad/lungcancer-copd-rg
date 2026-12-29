#!/usr/bin/env bash
# =============================================================================
# 05c_rg_all_pairs.sh - genetic correlations for ALL 15 pairs of the six GWAS
# (the thesis ran 8 pairs; this fills the matrix for the heatmap). Same LDSC call as step 05.
# Writes results/rgall_<trait>.log : that trait against every trait listed after it.
# =============================================================================
set -euo pipefail
source "$(dirname "$0")/../config.sh"
use_env "$ENV_LDSC"
TRAITS=(C3_BRONCHUS_LUNG_WIDE C3_LUNG_NONSMALL_WIDE J10_COPD SMOKING_DEPEND GSCAN_SmkInit GSCAN_CigDay)
for ((i=0; i<${#TRAITS[@]}-1; i++)); do
  files="munged/${TRAITS[$i]}.harm.sumstats.gz"
  for ((j=i+1; j<${#TRAITS[@]}; j++)); do files="$files,munged/${TRAITS[$j]}.harm.sumstats.gz"; done
  python "$LDSC_DIR/ldsc.py" --rg "$files" $LD --out "results/rgall_${TRAITS[$i]}" > /dev/null
  echo "=== ${TRAITS[$i]} ==="
  sed -n '/Summary of Genetic Correlation Results/,/^$/p' "results/rgall_${TRAITS[$i]}.log" | awk 'NR>1 && NF>3 {print $1, $2, $3, $4, $6}'
done
