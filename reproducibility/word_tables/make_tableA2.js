const { makeTable, t, p, note, landscape } = require("./common.js");
const rows = [
  ["Data download", "01_download.sh", "FinnGen DF13 summary statistics for the four endpoints", "data/finngen/*.gz"],
  ["", "01b_download_ref.sh", "Pan-UK Biobank LD scores (EUR, AFR)", "ref/UKBB.*.l2.ldscore.gz"],
  ["", "01c_download_gscan.sh", "GSCAN 2022 European summary statistics (without 23andMe)", "data/gscan/*.txt.gz"],
  ["Munging (QC)", "02_munge.sh", "LDSC munge_sumstats.py for FinnGen (A1 = alt, A2 = ref)", "munged/*.sumstats.gz; munge logs"],
  ["", "02c_munge_gscan.sh", "LDSC munge_sumstats.py for GSCAN (A1 = EFFECT_ALLELE)", "munged/GSCAN_*.sumstats.gz"],
  ["Harmonisation", "02b_harmonise.py", "Keeps SNPs in the LD reference with identical allele pairs in all six files", "munged/*.harm.sumstats.gz (1,066,399 SNPs)"],
  ["Heritability", "03_h2.sh", "LDSC SNP heritability (observed scale), Pan-UKB EUR LD scores", "results/h2_*.log"],
  ["Genetic correlation", "04_rg.sh", "LDSC genetic correlations among FinnGen and GSCAN traits", "results/rg_*.log"],
  ["Ancestry data", "05_panukb_counts.py", "Pan-UKB case counts by ancestry (phecodes 165.1, 496)", "results/panukb_case_counts_by_ancestry.tsv"],
  ["", "05b_panukb_all_defs.py", "All Pan-UKB lung cancer / COPD definitions with AFR/EUR counts and QC status", "results/panukb_lung_copd_all_definitions.tsv"],
  ["Genomic SEM", "06_genomicsem.R", "Multivariable LDSC and models of lung cancer–COPD beyond smoking", "results/gsem_*.tsv; gsem_ldsc_ldsc.log"],
  ["Risk variants", "07_gwascat_lung.py", "GWAS Catalog lung carcinoma associations → 156 lead variants", "results/gwascat_lung_lead_snps.tsv"],
  ["", "08_1kg_freq.sh", "Allele frequencies in 1000 Genomes GRCh38 (5 AFR, 3 EUR populations)", "results/1kg_lung_variant_af.tsv"],
  ["", "08b_af_compare.py", "Risk-allele frequency comparison, African vs European", "results/partb_risk_allele_freq.tsv"],
  ["Figures", "09_paper_figures.py", "Main-text figures from the committed result files", "fig/paper/*"],
  ["Population structure", "10_popgen_pca.sh", "1000 Genomes QC, LD pruning and PCA (PLINK 2)", "results/popgen/pca.eigenvec, pca.eigenval"],
  ["", "11_admixture.sh", "ADMIXTURE K = 2–6 with 5-fold cross-validation", "results/popgen/admixture/*"],
  ["", "12_popgen_figures.py", "PCA and ADMIXTURE figure", "fig/paper/Figure4_population_structure.*"],
  ["GWAS signals (re-run)", "02b_gwaslab_mqq.py", "GWASLab: standardisation, lead variants, λGC, Manhattan/QQ plots", "results/gwaslab/*; fig/gwaslab/*"],
  ["", "02d_gwaslab_publication.py", "GWASLab gene-labelled Manhattan, MAF-stratified QQ and 15q25 regional plots", "fig/gwaslab_pub/*"],
];
const table = makeTable(["Step", "Script", "What it does", "Main output"], rows, [2300, 2700, 5900, 4000], { mono: [1], size: 17 });
module.exports = { properties: landscape, children: [
  p([t("Table A2. ", { bold: true }), t("Analysis scripts.")], { keepNext: true }), table,
  note("Scripts are run in the order shown from the project root and are version-controlled at "
     + "https://github.com/shaimaayahyasaad/lungcancer-copd-rg. The two GWASLab scripts belong to the independent re-run used "
     + "to check reproducibility (December 2026) and are not part of the original repository."),
]};
