#!/usr/bin/env bash
# 1000 Genomes GRCh38: 5 African + 3 European populations -> common SNPs -> QC -> LD pruning -> PCA.
# Run from the project root inside the popgen conda environment:
#   bash scripts/10_popgen_pca.sh 2>&1 | tee logs/10_popgen_pca.log
set -euo pipefail
cd "$(dirname "$0")/.."
mkdir -p data/popgen results/popgen logs
REL=http://ftp.1000genomes.ebi.ac.uk/vol1/ftp/data_collections/1000_genomes_project/release/20190312_biallelic_SNV_and_INDEL

# 1. Stream each chromosome: our 800 samples, biallelic SNPs, minor allele frequency >= 5% in these samples.
for c in $(seq 1 22); do
  f=data/popgen/chr${c}.vcf.gz
  if [ -s "$f.csi" ]; then echo "chr$c already done, skipping"; continue; fi
  echo "chr$c: streaming and filtering ($(date +%H:%M))"
  bcftools view -S data/1kg/samples.txt --force-samples -m2 -M2 -v snps -Ou \
      "$REL/ALL.chr${c}.shapeit2_integrated_snvindels_v2a_27022019.GRCh38.phased.vcf.gz" \
    | bcftools +fill-tags -Ou -- -t AC,AN,AF \
    | bcftools view -q 0.05:minor -Oz -o "$f.tmp"
  mv "$f.tmp" "$f"
  bcftools index -f "$f"
  echo "chr$c: $(bcftools index -n "$f") SNPs kept"
done

# 2. Join chromosomes.
ls data/popgen/chr*.vcf.gz | sort -V > data/popgen/chr_list.txt
bcftools concat -f data/popgen/chr_list.txt -Oz -o data/popgen/all.vcf.gz
bcftools index -f data/popgen/all.vcf.gz

# 3. QC: assign IDs (no rsIDs in this release), drop SNPs missing in >2% of samples, exclude the MHC.
printf "6\t25000000\t34000000\tMHC\n" > data/popgen/mhc.bed
plink2 --vcf data/popgen/all.vcf.gz --set-all-var-ids '@:#:$r:$a' --new-id-max-allele-len 50 \
       --geno 0.02 --maf 0.05 --exclude bed1 data/popgen/mhc.bed --make-bed --out data/popgen/qc

# 4. LD pruning: window 50 SNPs, step 10, r^2 < 0.1.
plink2 --bfile data/popgen/qc --indep-pairwise 50 10 0.1 --out data/popgen/prune
plink2 --bfile data/popgen/qc --extract data/popgen/prune.prune.in --make-bed --out data/popgen/pruned

# 5. PCA (first 10 components).
plink2 --bfile data/popgen/pruned --pca 10 --out results/popgen/pca

echo "SNPs after QC: $(wc -l < data/popgen/qc.bim) | after pruning: $(wc -l < data/popgen/pruned.bim) | samples: $(wc -l < data/popgen/pruned.fam)"
echo "Finished $(date)"
