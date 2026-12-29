#!/usr/bin/env bash
# Runs 06_genomic_sem.R in the Genomic SEM environment (Methods 2.6).
set -euo pipefail
source "$(dirname "$0")/../config.sh"
use_env "$ENV_GSEM"
Rscript scripts/06_genomic_sem.R
