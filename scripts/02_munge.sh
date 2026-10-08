#!/usr/bin/env bash
# Munge FinnGen DF13 summary statistics into LDSC format.
# In FinnGen, beta is the effect of the ALT allele, so A1=alt, A2=ref.
set -euo pipefail
cd "$(dirname "$0")/.."
: "${LDSC_DIR:?Run 'source env/setup.sh' first}"
mkdir -p munged
tail -n +2 results/finngen_R13_endpoints.tsv | while IFS=$'\t' read -r t ncas ncon; do
  if [ -f "munged/$t.sumstats.gz" ]; then echo "$t: already munged, skipping"; continue; fi
  echo "$t: munging (cases=$ncas, controls=$ncon)"
  python "$LDSC_DIR/munge_sumstats.py" \
    --sumstats "data/finngen/finngen_R13_$t.gz" --out "munged/$t" \
    --snp rsids --a1 alt --a2 ref --p pval \
    --signed-sumstats beta,0 --frq af_alt \
    --N-cas "$ncas" --N-con "$ncon" > /dev/null
  echo "$t: done"
done
echo "All munging finished."
