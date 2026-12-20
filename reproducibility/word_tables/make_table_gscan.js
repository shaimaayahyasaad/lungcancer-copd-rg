// Table A5: the two GSCAN 2022 GWAS files
const fs = require("fs");
const { Document, Packer } = require("docx");
const { FONT, makeTable, t, p, panel, note, landscape } = require("./common.js");

const colsA = [
  ["CHR", "Chromosome (written as chr1–chr22)", "Not used (variants matched to the LD reference by rsID)"],
  ["POS", "Base-pair position", "Not used"],
  ["RSID", "dbSNP identifier", "Variant identifier (SNP)"],
  ["EFFECT_ALLELE", "Allele to which BETA refers", "Effect allele (A1)"],
  ["OTHER_ALLELE", "Other allele", "Other allele (A2)"],
  ["AF_1000G", "Allele frequency in the 1000 Genomes reference panel", "Minor allele frequency filter (MAF > 1%)"],
  ["BETA", "Effect estimate for the effect allele", "Sign of the Z-score"],
  ["SE", "Standard error of BETA", "Not used"],
  ["P", "Association p-value", "Converted to a Z-score"],
  ["N", "Sample size contributing to this variant", "Sample size; variants with N < 90th percentile ÷ 1.5 removed"],
];
const tableA = makeTable(["Column", "Content", "Use in LDSC processing (munge_sumstats.py)"], colsA, [2524, 5573, 6581], { mono: [0], size: 16 });

const filesB = [
  ["Smoking initiation (SmkInit)", "GSCAN_SmkInit_2022_GWAS_SUMMARY_STATS_EUR.txt.gz", "13,595,219", "8,321–805,431", "4,216,115 (31.0%)", "27,974", "269 MB"],
  ["Cigarettes per day (CigDay)", "GSCAN_CigDay_2022_GWAS_SUMMARY_STATS_EUR.txt.gz", "13,763,312", "[to fill]–326,497", "[to fill]", "4,687", "272 MB"],
];
const tableB = makeTable(["Trait", "File", "Variants", "N range", "MAF ≤ 1%", "p < 5 × 10⁻⁸", "Size"], filesB,
  [2300, 5300, 1350, 1650, 1700, 1278, 1100], { mono: [1], right: [2, 3, 4, 5, 6], size: 16 });

const ex = [
  ["chr10", "100000235", "rs11596870", "T", "C", "0.314115", "-0.00172", "0.002", "0.307956", "805431"],
  ["chr10", "100000943", "rs11190359", "A", "G", "0.0994036", "0.001", "0.003", "0.698626", "805431"],
  ["chr10", "100000954", "rs112887542", "T", "C", "0.00596421", "-0.00103", "0.01", "0.915726", "731450"],
  ["chr10", "100000979", "rs11190360", "C", "T", "0.054672", "-0.00012", "0.003", "0.972102", "805431"],
  ["chr10", "100001168", "rs182851655", "C", "T", "0.00497018", "-0.00807", "0.012", "0.513453", "771446"],
];
const tableC = makeTable(["CHR", "POS", "RSID", "EFFECT_ALLELE", "OTHER_ALLELE", "AF_1000G", "BETA", "SE", "P", "N"], ex,
  [900, 1250, 1650, 1900, 1900, 1300, 1200, 1000, 1300, 2278], { right: [1, 5, 6, 7, 8, 9], size: 16 });

const section = { properties: landscape, children: [
  p([t("Table A5. ", { bold: true }), t("The two GSCAN 2022 GWAS summary statistics files (European ancestry, 23andMe excluded).")], { keepNext: true }),
  panel("A. Columns (identical in both files)", true), tableA,
  panel("B. Files"), tableB,
  panel("C. First rows of the smoking initiation file"), tableC,
  note("Both files are in one archive (EUR_stratified.zip, 1.4 GB) from the University of Minnesota DRUM repository "
     + "(doi:10.13020/przg-dp88). Variants are the number of rows in each file; the maximum N equals the GSCAN sample size "
     + "(805,431 for SmkInit, 326,497 for CigDay). Because GSCAN is a meta-analysis of many cohorts, N varies between variants "
     + "(Panel C: 731,450 and 771,446 for two variants tested in fewer cohorts); LDSC munge_sumstats.py therefore removes "
     + "variants with N below the 90th percentile of N divided by 1.5. MAF ≤ 1% and genome-wide significant counts are before any filtering."),
]};
module.exports = section;
if (require.main === module) {
  const doc = new Document({ styles: { default: { document: { run: { font: FONT, size: 22 } } } }, sections: [section] });
  Packer.toBuffer(doc).then(b => { fs.writeFileSync("Table_GSCAN_2_GWAS.docx", b); console.log("written"); });
}
