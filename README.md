# Shared genetic architecture of lung cancer and COPD

Lung cancer and COPD share substantial germline genetic risk in FinnGen (genetic correlation rg = 0.64, SE 0.06), and about 40% of that shared genetic covariance remains after modelling genetic liability to smoking (Genomic SEM, p = 0.012). The same analysis cannot currently be done in African-ancestry populations with public data: Pan-UK Biobank has no non-European lung cancer analysis, and its African-ancestry COPD analyses (74–112 cases) fail quality control. Of 137 known lung carcinoma risk variants, 23 are absent from all five African 1000 Genomes populations analysed.

## Question

1. How much inherited (germline) genetic risk do lung cancer and COPD share?
2. How much of that overlap reflects genetic liability to smoking?
3. How do the frequencies of known lung cancer risk alleles differ between African and European populations?
4. Can the same question be answered for African-ancestry populations with public data?

## Data

| Source | Version | Used for |
| --- | --- | --- |
| FinnGen summary statistics | Data freeze 13 (DF13), public release | Lung cancer, NSCLC, COPD, smoking dependency |
| GSCAN smoking GWAS | 2022 release, European ancestry, 23andMe excluded | Smoking initiation, cigarettes per day |
| Pan-UK Biobank LD scores | `ld_release`, EUR | LD score regression reference |
| Pan-UK Biobank phenotype manifest | `sumstats_release` | Case counts and QC status by ancestry |
| GWAS Catalog REST API v2 | trait "lung carcinoma" | Genome-wide significant lung cancer risk variants |
| 1000 Genomes Project | GRCh38 `20190312_biallelic_SNV_and_INDEL` | Allele frequencies; population structure |

FinnGen DF13 endpoints (case and control counts from `finngen_R13_manifest.tsv`):

| Endpoint | Description | Cases | Controls |
| --- | --- | --- | --- |
| C3_BRONCHUS_LUNG_WIDE | Lung cancer (primary) | 10,304 | 372,159 |
| C3_LUNG_NONSMALL_WIDE | Non-small cell lung cancer | 6,868 | 372,159 |
| J10_COPD | COPD | 25,466 | 405,986 |
| SMOKING_DEPEND | Smoking dependency | 3,508 | 494,818 |

GSCAN 2022 European N: smoking initiation 805,431; cigarettes per day 326,497.

## Methods

- **Munging:** LDSC `munge_sumstats.py` (MAF > 1%, strand-ambiguous SNPs and indels removed). FinnGen effect allele = `alt`; GSCAN effect allele = `EFFECT_ALLELE`.
- **Harmonisation:** all six traits restricted to Pan-UKB EUR LD-reference SNPs with identical alleles across files: 1,066,399 SNPs (72 multi-allelic SNPs removed).
- **Heritability and genetic correlation:** LD score regression (Python 3 port of LDSC, [CBIIT/ldsc](https://github.com/CBIIT/ldsc)) with Pan-UKB EUR LD scores. Heritability Z > 4 required before interpreting rg.
- **Beyond smoking:** Genomic SEM 0.0.5 (R 4.3). Saturated models regress lung cancer and COPD on smoking initiation, cigarettes per day, or both, with a free residual covariance between the two diseases.
- **Risk-allele frequencies:** GWAS Catalog lung carcinoma associations with p ≤ 5 × 10⁻⁸ (156 variants from 24 studies); risk-allele frequencies computed with bcftools `+fill-tags` in five African (YRI, ESN, GWD, MSL, LWK; n = 503) and three European (CEU, GBR, TSI; n = 297) 1000 Genomes populations.
- **Population structure:** common biallelic SNPs (MAF ≥ 5%), MHC excluded, LD-pruned (r² < 0.1); PCA with PLINK 2 and ADMIXTURE 1.3.0 for K = 2–6 with cross-validation.
- **African-ancestry data:** case counts and QC status for every lung cancer and COPD definition in the Pan-UKB phenotype manifest.

## Results

### Heritability (observed scale)

| Endpoint | h² (SE) | Z | Intercept (SE) |
| --- | --- | --- | --- |
| Lung cancer | 0.0111 (0.0019) | ≈ 5.8 | 1.0813 (0.0090) |
| NSCLC | 0.0079 (0.0016) | ≈ 4.9 | 1.0643 (0.0086) |
| COPD | 0.0348 (0.0026) | ≈ 13.4 | 1.1493 (0.0120) |
| Smoking dependency | 0.0053 (0.0011) | ≈ 4.8 | 1.0345 (0.0081) |

### Genetic correlations (LDSC)

| Pair | rg | SE | gcov_int (SE) |
| --- | --- | --- | --- |
| Lung cancer – COPD | 0.640 | 0.056 | 0.208 (0.007) |
| NSCLC – COPD | 0.646 | 0.070 | 0.171 (0.008) |
| Lung cancer – smoking initiation (GSCAN) | 0.484 | 0.059 | 0.013 (0.008) |
| Lung cancer – cigarettes per day (GSCAN) | 0.544 | 0.097 | 0.012 (0.012) |
| COPD – smoking initiation (GSCAN) | 0.541 | 0.032 | 0.024 (0.009) |
| COPD – cigarettes per day (GSCAN) | 0.576 | 0.046 | 0.019 (0.013) |
| Lung cancer – smoking dependency (FinnGen) | 0.822 | 0.123 | 0.057 (0.007) |
| COPD – smoking dependency (FinnGen) | 0.845 | 0.090 | 0.166 (0.007) |

All p < 0.0001.

### Genetic correlation beyond smoking (Genomic SEM)

| Smoking measures modelled | Residual covariance, standardised (SE) | p | Residual rg | Share not via smoking |
| --- | --- | --- | --- | --- |
| Smoking initiation | 0.378 (0.109) | 5.4 × 10⁻⁴ | 0.51 | 60% |
| Cigarettes per day | 0.400 (0.099) | 5.0 × 10⁻⁵ | 0.53 | 63% |
| Both | 0.253 (0.100) | 0.012 | 0.41 | 40% |

Share not via smoking = standardised residual covariance / total rg (0.634 in Genomic SEM's LDSC step).

### African-ancestry data in Pan-UK Biobank

| Definition | Ancestries analysed | Passing QC | AFR cases | AFR analysed | EUR cases |
| --- | --- | --- | --- | --- | --- |
| Lung cancer, phecode 165.1 | EUR | none | — | — | 3,337 |
| Lung cancer, ICD-10 C34 | EUR | none | — | — | 3,048 |
| COPD, phecode 496 | AFR, EUR | none | 112 | 6,111 | 14,310 |
| Chronic bronchitis, phecode 496.2 | AFR, CSA, EUR | CSA, EUR | 77 | 6,076 | 11,764 |
| Obstructive chronic bronchitis, phecode 496.21 | AFR, CSA, EUR | CSA, EUR | 74 | 6,073 | 11,537 |
| COPD, ICD-10 J44 | AFR, CSA, EUR | CSA, EUR | 74 | 6,636 | 11,536 |

AFR analysed = cases + controls.

### Lung cancer risk-allele frequencies, African vs European (1000 Genomes)

137 of 156 variants analysed (14 not in 1000 Genomes, 5 allele mismatches).

| Measure | Variants | Share of 137 |
| --- | --- | --- |
| Risk allele absent in all five African populations | 23 | 17% |
| Risk allele < 1% in pooled African samples | 39 | 28% |
| of which ≥ 5% in pooled European samples | 31 | 23% |
| European–African frequency difference > 0.20 | 28 | 20% |

### Population structure (1000 Genomes, 800 individuals)

7,838,962 SNPs after QC; 403,146 after LD pruning.

- **PCA:** PC1 (82.0% of the variance in the top 10 PCs) separates African from European samples; PC2 (4.7%) separates the East African Luhya (LWK) from the West African populations; PC3 (2.8%) separates the two Nigerian populations from Gambian and Kenyan samples. CEU, GBR and TSI overlap.
- **ADMIXTURE:** cross-validation error 0.46946 (K=2), 0.46801 (K=3), **0.46785 (K=4, lowest of K=2–6)**, 0.46814 (K=5), 0.46851 (K=6) (`results/popgen/admixture/cv_errors.txt`).

Mean ancestry proportions at K=4 (component order as output by ADMIXTURE):

| Population | C1 | C2 | C3 | C4 |
| --- | --- | --- | --- | --- |
| GWD (Gambia) | 0.956 | 0.037 | 0.007 | 0.000 |
| MSL (Sierra Leone) | 0.715 | 0.285 | 0.000 | 0.000 |
| ESN (Nigeria) | 0.208 | 0.744 | 0.000 | 0.048 |
| YRI (Nigeria) | 0.014 | 0.577 | 0.001 | 0.408 |
| LWK (Kenya) | 0.001 | 0.006 | 0.009 | 0.984 |
| CEU / GBR / TSI | 0.000 | 0.000 | 1.000 | 0.000 |

The African samples resolve into at least three ancestry components while the European samples form one, so a single pooled "African" reference averages over real structure.

## Limitations

- **Sample overlap.** FinnGen endpoints share participants (gcov_int 0.208 for lung cancer–COPD); LDSC estimates this separately, so rg is corrected for it.
- **Smoking.** Initiation and quantity do not capture duration or cessation, so the Genomic SEM residual is an upper bound on sharing beyond smoking.
- **LDSC intercepts.** All heritability intercepts exceed 1 (1.03–1.15), most likely reflecting the mismatch between Finnish samples and the UK Biobank LD reference; residual confounding cannot be excluded.
- **Population.** FinnGen is a Finnish cohort, a genetically distinct European population.
- **Case definitions.** Registry and ICD-code endpoints, not clinical review.
- **Imputation quality.** FinnGen files lack an INFO column; restriction to LD-reference SNPs mitigates this.
- **Ancestry.** All estimates are European. African-ancestry estimates are not possible with current public data.

## Reproduce

Requires a Linux system with conda and internet access; the population-structure step needs about 3 GB more disk and several hours on 2 CPU cores. FinnGen DF13 summary statistics are public and are downloaded directly by `scripts/01_download.sh`.

```bash
git clone https://github.com/shaimaayahyasaad/lungcancer-copd-rg.git
cd lungcancer-copd-rg
git clone https://github.com/CBIIT/ldsc.git tools/ldsc
conda create -y -n ldsc -c conda-forge --override-channels python=3.11 pip
conda activate ldsc
pip install -r env/requirements.txt
source env/setup.sh

bash scripts/01_download.sh              # FinnGen DF13
bash scripts/01b_download_ref.sh         # Pan-UKB LD scores
bash scripts/01c_download_gscan.sh       # GSCAN 2022 EUR zip
unzip -o -j data/gscan/EUR_stratified.zip "*SmkInit*" "*CigDay*" -x "__MACOSX/*" -d data/gscan/
bash scripts/02_munge.sh
bash scripts/02c_munge_gscan.sh
python scripts/02b_harmonise.py
bash scripts/03_h2.sh
bash scripts/04_rg.sh

mkdir -p data/panukb
curl -fSL -o data/panukb/phenotype_manifest.tsv.bgz \
  https://pan-ukb-us-east-1.s3.amazonaws.com/sumstats_release/phenotype_manifest.tsv.bgz
python scripts/05_panukb_counts.py
python scripts/05b_panukb_all_defs.py

# Genomic SEM (separate R environment; package list in env/gsem_conda_packages.txt)
mkdir -p ref/gsem_eur
ln -sf ../UKBB.EUR.rsid.l2.ldscore.gz ref/gsem_eur/1.l2.ldscore.gz
ln -sf ../UKBB.EUR.rsid.l2.M_5_50 ref/gsem_eur/1.l2.M_5_50
Rscript scripts/06_genomicsem.R

# Part B: GWAS Catalog variants and 1000 Genomes frequencies (bcftools in the bcf env; Python in ldsc)
python scripts/07_gwascat_lung.py
bash scripts/08_1kg_freq.sh
python scripts/08b_af_compare.py

# Figures
python scripts/09_paper_figures.py

# Population structure (popgen env: plink2, admixture, bcftools)
bash scripts/10_popgen_pca.sh
bash scripts/11_admixture.sh
python scripts/12_popgen_figures.py      # ldsc env
```

Notes: this LDSC port needs numpy < 2 (pinned in `env/requirements.txt`). Genomic SEM reads the genome-wide Pan-UKB LD file as a single "chromosome 1" file (`chr = 1`); it sorts SNPs by the CHR and BP columns inside the file.

## Reproducibility

The whole analysis is being re-run from the raw data with an independent pipeline in [`reproducibility/`](reproducibility/) (December 2026). So far:

- **Downloads:** FinnGen, GSCAN, Pan-UKB, GWAS Catalog (630 → 552 → 156 variants) and the 1000 Genomes panel match.
- **Munging:** every filter count, SNPs written and mean χ² are identical for all six GWAS ([`results/rerun/munge_rerun_vs_thesis.tsv`](results/rerun/munge_rerun_vs_thesis.tsv)).
- **GWAS signals (new):** Manhattan, QQ and 15q25 regional plots with GWASLab 4.2.3. The 15q25 locus (CHRNA5-A3-B4) is the top signal for lung cancer, NSCLC, COPD, smoking dependency and cigarettes per day, but not smoking initiation ([`results/rerun/gwaslab_summary.tsv`](results/rerun/gwaslab_summary.tsv), [`fig/thesis/`](fig/thesis/)).
- **Remaining steps** (harmonisation, heritability, rg, Genomic SEM, population structure) are listed with their status in [`reproducibility/README.md`](reproducibility/README.md).

## Acknowledgements

We thank the participants and investigators of the FinnGen study (Kurki MI et al., *Nature* 613:508–518, 2023), the GSCAN consortium (Saunders GRB et al., *Nature* 612:720–724, 2022), the Pan-UK Biobank team (Karczewski KJ et al., *Nature Genetics* 57:2408–2417, 2025; results released under CC BY 4.0) and UK Biobank, the NHGRI-EBI GWAS Catalog (Sollis E et al., *Nucleic Acids Research* 51:D977–D985, 2023) and the 1000 Genomes Project (The 1000 Genomes Project Consortium, *Nature* 526:68–74, 2015; high-coverage data: Byrska-Bishop M et al., *Cell* 185:3426–3440, 2022). Methods: LD score regression (Bulik-Sullivan B et al., *Nature Genetics*, 2015), Genomic SEM (Grotzinger AD et al., *Nature Human Behaviour*, 2019), PLINK 2, ADMIXTURE (Alexander DH et al., *Genome Research*, 2009) and GWASLab (He Y et al., Jxiv preprint, 2023, doi:10.51094/jxiv.370). Computation was supported by a UNESCO VERLAB high-performance computing fellowship.

## License

Code: MIT (see LICENSE). Input data remain under the terms of their providers (FinnGen, GSCAN, Pan-UKB under CC BY 4.0, GWAS Catalog, 1000 Genomes).
