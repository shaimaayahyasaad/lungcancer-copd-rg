#!/usr/bin/env bash
# =============================================================================
# 01_download.sh - all input data (run on the login node: needs internet).
#   FinnGen DF13 summary statistics (4 endpoints + manifest)       ~3.2 GB
#   Pan-UKB EUR LD scores (genome-wide) + M_5_50                    small
#   GSCAN 2022 EUR (23andMe excluded), SmkInit and CigDay           zip, several GB
#   Pan-UKB phenotype manifest; 1000 Genomes sample panel           small
# Re-running is safe: complete files are skipped, partial ones resume.
# =============================================================================
set -euo pipefail
source "$(dirname "$0")/../config.sh"
get() { curl -fSL --retry 5 --retry-delay 10 -C - -o "$2" "$1"; }

avail_gb=$(( $(df -Pk "$PROJ" | awk 'NR==2{print $4}') / 1024 / 1024 ))
log "Free space: ${avail_gb} GB (need ~20 GB including population-structure files)"
[ "$avail_gb" -ge 20 ] || { echo "ERROR: free at least 20 GB first" >&2; exit 1; }

# FinnGen DF13
[ -s data/finngen/finngen_R13_manifest.tsv ] || get "$FINNGEN_BASE/finngen_R13_manifest.tsv" data/finngen/finngen_R13_manifest.tsv
for t in $ENDPOINTS; do
  f=data/finngen/finngen_R13_${t}.gz
  if [ -f "$f" ] && gzip -t "$f" 2>/dev/null; then log "$t: present and intact"; continue; fi
  log "$t: downloading"; get "$FINNGEN_BASE/finngen_R13_${t}.gz" "$f"
  gzip -t "$f" && log "$t: complete and intact"
done
# Case/control counts from the manifest header (num_cases, num_controls)
awk -F'\t' -v E="$ENDPOINTS" 'NR==1{for(i=1;i<=NF;i++){h[$i]=i}; c=h["num_cases"]; k=h["num_controls"];
  if(!c||!k){print "ERROR: manifest has no num_cases/num_controls column" > "/dev/stderr"; exit 1}
  print "phenocode\tnum_cases\tnum_controls"; n=split(E,e," "); for(j=1;j<=n;j++) want[e[j]]=j; next}
  ($1 in want){row[want[$1]]=$1"\t"$c"\t"$k} END{for(j=1;j<=n;j++) print row[j]}' \
  data/finngen/finngen_R13_manifest.tsv > results/finngen_R13_endpoints.tsv
cat results/finngen_R13_endpoints.tsv

# Pan-UKB LD scores (the .M_5_50 file is renamed to share the LD score prefix)
[ -s ref/UKBB.EUR.rsid.l2.ldscore.gz ] || get "$PANUKB_LD_BASE/UKBB.EUR.rsid.l2.ldscore.gz" ref/UKBB.EUR.rsid.l2.ldscore.gz
[ -s ref/UKBB.EUR.rsid.l2.M_5_50 ]     || get "$PANUKB_LD_BASE/UKBB.EUR.l2.M_5_50"         ref/UKBB.EUR.rsid.l2.M_5_50

# GSCAN 2022
if ! ls data/gscan/GSCAN_SmkInit_2022_GWAS_SUMMARY_STATS_EUR.txt.gz data/gscan/GSCAN_CigDay_2022_GWAS_SUMMARY_STATS_EUR.txt.gz >/dev/null 2>&1; then
  get "$GSCAN_URL" data/gscan/EUR_stratified.zip
  unzip -o -j data/gscan/EUR_stratified.zip "*SmkInit*" "*CigDay*" -x "__MACOSX/*" -d data/gscan/
fi
ls -l data/gscan/

# Pan-UKB phenotype manifest and 1000 Genomes panel
[ -s data/panukb/phenotype_manifest.tsv.bgz ] || get "$PANUKB_MANIFEST" data/panukb/phenotype_manifest.tsv.bgz
[ -s data/1kg/panel.tsv ] || get "$KG_PANEL" data/1kg/panel.tsv
log "Downloads complete."; du -sh data ref
