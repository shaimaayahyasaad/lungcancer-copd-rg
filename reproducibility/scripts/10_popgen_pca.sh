#!/usr/bin/env bash
# =============================================================================
# 10_popgen_pca.sh - population structure, part 1: QC, LD pruning, PCA (Methods 2.9)
# 1000 Genomes GRCh38, 800 samples (5 African + 3 European populations).
# Per chromosome: biallelic SNPs with MAF >= 5% in these samples (streamed over https).
# Then: variant IDs chr:pos:ref:alt, missingness <= 2%, MAF >= 5%, MHC (chr6:25-34 Mb)
# excluded, LD pruning (window 50, step 10, r2 < 0.1), PCA with 10 components.
# Takes several hours and ~3 GB of disk. Needs internet (see README for SLURM).
# =============================================================================
set -euo pipefail
source "$(dirname "$0")/../config.sh"
use_env "$ENV_POPGEN"
[ -s data/1kg/samples.txt ] || { echo "Run scripts/09_1kg_frequencies.sh first (it writes the sample list)." >&2; exit 1; }

for c in $(seq 1 22); do
  f=data/popgen/chr${c}.vcf.gz
  if [ -s "$f.csi" ]; then log "chr$c already done"; continue; fi
  log "chr$c: streaming and filtering"
  bcftools view -S data/1kg/samples.txt --force-samples -m2 -M2 -v snps -Ou "$(kg_vcf "$c")" \
    | bcftools +fill-tags -Ou -- -t AC,AN,AF \
    | bcftools view -q 0.05:minor -Oz -o "$f.tmp"
  mv "$f.tmp" "$f"; bcftools index -f "$f"
  log "chr$c: $(bcftools index -n "$f") SNPs kept"
done

ls data/popgen/chr*.vcf.gz | sort -V > data/popgen/chr_list.txt
bcftools concat -f data/popgen/chr_list.txt -Oz -o data/popgen/all.vcf.gz
bcftools index -f data/popgen/all.vcf.gz

printf "6\t25000000\t34000000\tMHC\n" > data/popgen/mhc.bed
plink2 --vcf data/popgen/all.vcf.gz --set-all-var-ids '@:#:$r:$a' --new-id-max-allele-len 50 \
       --geno 0.02 --maf 0.05 --exclude bed1 data/popgen/mhc.bed --threads "$THREADS" \
       --make-bed --out data/popgen/qc
plink2 --bfile data/popgen/qc --indep-pairwise 50 10 0.1 --threads "$THREADS" --out data/popgen/prune
plink2 --bfile data/popgen/qc --extract data/popgen/prune.prune.in --threads "$THREADS" --make-bed --out data/popgen/pruned
plink2 --bfile data/popgen/pruned --pca 10 --threads "$THREADS" --out results/popgen/pca

{ echo -e "metric\tvalue"
  echo -e "snps_after_qc\t$(wc -l < data/popgen/qc.bim)"
  echo -e "snps_after_pruning\t$(wc -l < data/popgen/pruned.bim)"
  echo -e "samples\t$(wc -l < data/popgen/pruned.fam)"; } | tee results/popgen/popgen_counts.tsv
cp data/popgen/pruned.fam results/popgen/pruned.fam
log "PCA done."
