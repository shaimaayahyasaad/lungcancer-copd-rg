#!/usr/bin/env bash
# GSCAN 2022 European summary statistics (Saunders et al., Nature 2022; DRUM doi:10.13020/przg-dp88).
set -euo pipefail
cd "$(dirname "$0")/.."
mkdir -p data/gscan
URL=https://conservancy.umn.edu/server/api/core/bitstreams/4e3247b6-f2b8-4d5b-824e-bb88a8e9978a/content
curl -fL --retry 5 --retry-delay 10 -C - -o data/gscan/EUR_stratified.zip "$URL"
ls -l data/gscan/EUR_stratified.zip
