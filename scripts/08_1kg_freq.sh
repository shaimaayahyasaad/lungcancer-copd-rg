#!/usr/bin/env bash
# Allele frequencies of GWAS Catalog lung carcinoma variants in 1000 Genomes GRCh38 (5 AFR, 3 EUR populations).
set -euo pipefail
cd "$(dirname "$0")/.."
mkdir -p data/1kg
REL=http://ftp.1000genomes.ebi.ac.uk/vol1/ftp/data_collections/1000_genomes_project/release/20190312_biallelic_SNV_and_INDEL
curl -fsSL -o data/1kg/panel.tsv https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/release/20130502/integrated_call_samples_v3.20130502.ALL.panel
awk 'NR>1 && $2 ~ /^(YRI|GWD|MSL|ESN|LWK|CEU|GBR|TSI)$/ {print $1"\t"$2}' data/1kg/panel.tsv > data/1kg/groups.tsv
cut -f1 data/1kg/groups.tsv > data/1kg/samples.txt
awk -F'\t' 'NR>1 {print $3"\t"$4}' results/gwascat_lung_lead_snps.tsv | sort -k1,1n -k2,2n > data/1kg/regions.tsv
echo "Samples per population:"; cut -f2 data/1kg/groups.tsv | sort | uniq -c
echo "Variant positions: $(wc -l < data/1kg/regions.tsv)"
OUT=results/1kg_lung_variant_af.tsv
printf "CHROM\tPOS\tREF\tALT\tAF_YRI\tAF_GWD\tAF_MSL\tAF_ESN\tAF_LWK\tAF_CEU\tAF_GBR\tAF_TSI\n" > "$OUT"
for c in $(cut -f1 data/1kg/regions.tsv | sort -nu); do
  echo "chr$c ..."
  awk -v c="$c" '$1==c' data/1kg/regions.tsv > data/1kg/regions_chr.tsv
  bcftools view -R data/1kg/regions_chr.tsv -S data/1kg/samples.txt --force-samples -Ou \
    "$REL/ALL.chr${c}.shapeit2_integrated_snvindels_v2a_27022019.GRCh38.phased.vcf.gz" \
  | bcftools +fill-tags -Ou -- -S data/1kg/groups.tsv -t AF \
  | bcftools query -f '%CHROM\t%POS\t%REF\t%ALT\t%AF_YRI\t%AF_GWD\t%AF_MSL\t%AF_ESN\t%AF_LWK\t%AF_CEU\t%AF_GBR\t%AF_TSI\n' >> "$OUT"
done
echo "Rows written: $(($(wc -l < "$OUT") - 1))"
