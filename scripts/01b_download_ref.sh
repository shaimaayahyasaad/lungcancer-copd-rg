#!/usr/bin/env bash
# Download Pan-UKB LD scores (EUR and AFR), genome-wide files.
set -euo pipefail
cd "$(dirname "$0")/.."
mkdir -p ref
BASE=https://pan-ukb-us-east-1.s3.amazonaws.com/ld_release
for POP in EUR AFR; do
  curl -fSL --retry 5 -o "ref/UKBB.${POP}.rsid.l2.ldscore.gz" "$BASE/UKBB.${POP}.rsid.l2.ldscore.gz"
  curl -fSL --retry 5 -o "ref/UKBB.${POP}.rsid.l2.M_5_50" "$BASE/UKBB.${POP}.l2.M_5_50"
done
echo "Done."
ls -lh ref/
