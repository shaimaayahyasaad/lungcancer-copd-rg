#!/usr/bin/env bash
# =============================================================================
# 02_munge.sh - QC and LDSC formatting of the six GWAS (Methods 2.2)
# FinnGen: beta is the effect of the ALT allele -> A1 = alt, A2 = ref; N from cases + controls.
# GSCAN:   BETA refers to EFFECT_ALLELE -> A1 = EFFECT_ALLELE; per-SNP N column.
# munge_sumstats.py defaults: MAF > 1%, P in (0,1], SNPs only, strand-ambiguous removed,
# duplicated rsIDs removed. FinnGen and GSCAN have no INFO column.
# =============================================================================
set -euo pipefail
source "$(dirname "$0")/../config.sh"
use_env "$ENV_LDSC"

tail -n +2 results/finngen_R13_endpoints.tsv | while IFS=$'\t' read -r t ncas ncon; do
  if [ -s "munged/$t.sumstats.gz" ]; then log "$t: already munged"; continue; fi
  log "$t: munging (cases $ncas, controls $ncon)"
  python "$LDSC_DIR/munge_sumstats.py" --sumstats "data/finngen/finngen_R13_$t.gz" --out "munged/$t" \
    --snp rsids --a1 alt --a2 ref --p pval --signed-sumstats beta,0 --frq af_alt \
    --N-cas "$ncas" --N-con "$ncon" > /dev/null
done
for t in SmkInit CigDay; do
  if [ -s "munged/GSCAN_$t.sumstats.gz" ]; then log "GSCAN_$t: already munged"; continue; fi
  log "GSCAN_$t: munging"
  python "$LDSC_DIR/munge_sumstats.py" --sumstats "data/gscan/GSCAN_${t}_2022_GWAS_SUMMARY_STATS_EUR.txt.gz" \
    --out "munged/GSCAN_$t" --snp RSID --a1 EFFECT_ALLELE --a2 OTHER_ALLELE --p P \
    --signed-sumstats BETA,0 --frq AF_1000G --N-col N > /dev/null
done

# QC summary (same lines as reported in the thesis)
{
  for t in $ENDPOINTS; do
    echo "=== $t ==="
    grep -E "Allele 1|Allele frequency|^Read|^Removed|^Writing|^Mean chi" "munged/$t.log"
  done
  for t in SmkInit CigDay; do echo "=== GSCAN_$t ==="; grep -E "^Read|^Removed|^Writing|^Mean chi" "munged/GSCAN_$t.log"; done
} > results/munge_qc_summary.txt
cat results/munge_qc_summary.txt
log "Munging done."
