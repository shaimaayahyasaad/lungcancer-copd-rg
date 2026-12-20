#!/usr/bin/env bash
# =============================================================================
# run_all.sh - runs the whole Chapter 2 analysis from scratch, then checks it
# against the thesis values. Every step writes logs/<step>.log.
#   bash run_all.sh            all steps (population structure takes several hours)
#   bash run_all.sh 04         start again from step 04 (earlier outputs are kept)
# Run inside tmux on the login node (steps 01, 08, 09, 10 need internet).
# =============================================================================
set -euo pipefail
cd "$(dirname "$0")"
source config.sh
START="${1:-01}"
STEPS=(
  "01|bash scripts/01_download.sh"
  "02|bash scripts/02_munge.sh"
  "03|bash -c 'source config.sh; use_env $ENV_LDSC; python scripts/03_harmonise.py'"
  "04|bash scripts/04_heritability.sh"
  "05|bash scripts/05_genetic_correlation.sh"
  "06|bash scripts/06_genomic_sem.sh"
  "07|bash -c 'source config.sh; use_env $ENV_LDSC; python scripts/07_panukb_ancestry.py'"
  "08|bash -c 'source config.sh; use_env $ENV_LDSC; python scripts/08_gwas_catalog.py'"
  "09|bash scripts/09_1kg_frequencies.sh"
  "10|bash scripts/10_popgen_pca.sh"
  "11|bash scripts/11_admixture.sh"
  "12|bash -c 'source config.sh; use_env $ENV_LDSC; python scripts/12_popgen_summary.py'"
  "13|bash -c 'source config.sh; use_env $ENV_LDSC; python scripts/13_compare_with_thesis.py'"
)
for s in "${STEPS[@]}"; do
  n="${s%%|*}"; cmd="${s#*|}"
  [ "$((10#$n))" -lt "$((10#$START))" ] && continue
  log "===== step $n ====="
  if ! eval "$cmd" > "logs/step$n.log" 2>&1; then
    log "Step $n FAILED. Last lines of logs/step$n.log:"; tail -20 "logs/step$n.log"
    echo "Fix the problem, then continue with:  bash run_all.sh $n"; exit 1
  fi
  tail -5 "logs/step$n.log"
done
log "All steps finished. Reproducibility report: results/reproducibility_report.csv"
