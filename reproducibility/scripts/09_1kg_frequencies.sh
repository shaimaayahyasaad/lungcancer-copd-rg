#!/usr/bin/env bash
# =============================================================================
# 09_1kg_frequencies.sh - risk-allele frequencies in 1000 Genomes GRCh38 (Methods 2.8)
# Five African (YRI, GWD, MSL, ESN, LWK) and three European (CEU, GBR, TSI) populations.
# bcftools reads only the variant positions over https (needs internet: login node).
# Run for today's GWAS Catalog list and for the thesis list.
# =============================================================================
set -euo pipefail
source "$(dirname "$0")/../config.sh"
use_env "$ENV_POPGEN"

awk -v P="$POPS_AFR $POPS_EUR" 'BEGIN{n=split(P,p," "); for(i=1;i<=n;i++) w[p[i]]=1}
  NR>1 && ($2 in w) {print $1"\t"$2}' data/1kg/panel.tsv > data/1kg/groups.tsv
cut -f1 data/1kg/groups.tsv > data/1kg/samples.txt
echo "Samples per population:"; cut -f2 data/1kg/groups.tsv | sort | uniq -c
bcftools query -l "$(kg_vcf 22)" > data/1kg/samples_in_release.txt     # NA18498 is not in this release
echo "Requested samples missing from the release: $(grep -cvxFf data/1kg/samples_in_release.txt data/1kg/samples.txt || true)"

for list in today thesis; do
  src=results/gwascat_lung_lead_snps.tsv; [ "$list" = thesis ] && src=expected/thesis_gwascat_lead_snps.tsv
  awk -F'\t' 'NR==1{for(i=1;i<=NF;i++) h[$i]=i; next} {print $h["chrom"]"\t"$h["pos"]}' "$src" | sort -k1,1n -k2,2n -u > data/1kg/regions_$list.tsv
  out=results/1kg_lung_variant_af_$list.tsv
  printf "CHROM\tPOS\tREF\tALT\tAF_YRI\tAF_GWD\tAF_MSL\tAF_ESN\tAF_LWK\tAF_CEU\tAF_GBR\tAF_TSI\n" > "$out"
  for c in $(cut -f1 data/1kg/regions_$list.tsv | sort -nu); do
    log "$list list: chr$c"
    awk -v c="$c" '$1==c' data/1kg/regions_$list.tsv > data/1kg/regions_chr.tsv
    bcftools view -R data/1kg/regions_chr.tsv -S data/1kg/samples.txt --force-samples -Ou "$(kg_vcf "$c")" \
      | bcftools +fill-tags -Ou -- -S data/1kg/groups.tsv -t AF \
      | bcftools query -f '%CHROM\t%POS\t%REF\t%ALT\t%AF_YRI\t%AF_GWD\t%AF_MSL\t%AF_ESN\t%AF_LWK\t%AF_CEU\t%AF_GBR\t%AF_TSI\n' >> "$out"
  done
  log "$list list: $(($(wc -l < "$out") - 1)) records"
done

use_env "$ENV_LDSC"
python scripts/09b_af_compare.py today
python scripts/09b_af_compare.py thesis
