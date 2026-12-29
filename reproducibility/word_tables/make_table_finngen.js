// Table A4: the four FinnGen DF13 GWAS files
const fs = require("fs");
const { Document, Packer } = require("docx");
const { FONT, makeTable, t, p, panel, note, landscape } = require("./common.js");

const colsA = [
  ["#chrom", "Chromosome", "Not used (variants matched to the LD reference by rsID)"],
  ["pos", "Base-pair position (GRCh38)", "Not used"],
  ["ref", "Reference allele", "Other allele (A2)"],
  ["alt", "Alternative allele; the allele to which beta refers", "Effect allele (A1)"],
  ["rsids", "dbSNP identifier(s)", "Variant identifier (SNP)"],
  ["nearest_genes", "Nearest gene(s)", "Not used"],
  ["pval", "Association p-value", "Converted to a Z-score"],
  ["mlogp", "−log10(p-value)", "Not used"],
  ["beta", "Effect estimate for the alt allele", "Sign of the Z-score"],
  ["sebeta", "Standard error of beta", "Not used"],
  ["af_alt", "Alt-allele frequency, all samples", "Minor allele frequency filter (MAF > 1%)"],
  ["af_alt_cases", "Alt-allele frequency in cases", "Not used"],
  ["af_alt_controls", "Alt-allele frequency in controls", "Not used"],
];
const tableA = makeTable(["Column", "Content", "Use in LDSC processing (munge_sumstats.py)"], colsA, [2524, 5573, 6581], { mono: [0], size: 16 });

const filesB = [
  ["Lung cancer", "finngen_R13_C3_BRONCHUS_LUNG_WIDE.gz", "10,304", "372,159", "21,325,087", "768 MB"],
  ["Non-small cell lung cancer", "finngen_R13_C3_LUNG_NONSMALL_WIDE.gz", "6,868", "372,159", "21,325,006", "768 MB"],
  ["COPD", "finngen_R13_J10_COPD.gz", "25,466", "405,986", "21,326,060", "770 MB"],
  ["Smoking dependency", "finngen_R13_SMOKING_DEPEND.gz", "3,508", "494,818", "21,327,006", "765 MB"],
];
const tableB = makeTable(["Trait", "File", "Cases", "Controls", "Variants", "Size (compressed)"], filesB,
  [2524, 4942, 1577, 1683, 2059, 1893], { mono: [1], right: [2, 3, 4, 5], size: 16 });

const r = (e, v) => [e, ...v];
const ex = [
  r("Lung cancer", ["1", "13668", "G", "A", "rs2691328", "DDX11L1", "0.98341", "0.00726552", "0.00351855", "0.169207", "0.00599364", "0.00624106", "0.00598679"]),
  r("", ["1", "14506", "G", "A", "rs1240557819", "WASH7P", "0.447678", "0.349034", "-0.148446", "0.195505", "0.00463015", "0.00431643", "0.00463884"]),
  r("NSCLC", ["1", "13668", "G", "A", "rs2691328", "DDX11L1", "0.93455", "0.0293975", "-0.0168465", "0.205141", "0.0059902", "0.0061747", "0.00598679"]),
  r("", ["1", "14506", "G", "A", "rs1240557819", "WASH7P", "0.330057", "0.481411", "-0.229426", "0.23555", "0.00463138", "0.00422733", "0.00463884"]),
  r("COPD", ["1", "13668", "G", "A", "rs2691328", "DDX11L1", "0.991431", "0.00373764", "0.00121583", "0.113203", "0.00598173", "0.00611696", "0.00597324"]),
  r("", ["1", "14506", "G", "A", "rs1240557819", "WASH7P", "0.079873", "1.0976", "0.216507", "0.123618", "0.00464182", "0.00487863", "0.00462696"]),
  r("Smoking dep.", ["1", "13668", "G", "A", "rs2691328", "DDX11L1", "0.873546", "0.0587144", "-0.0445481", "0.279902", "0.00598603", "0.00618586", "0.00598461"]),
  r("", ["1", "14506", "G", "A", "rs1240557819", "WASH7P", "0.488677", "0.310978", "0.220117", "0.317898", "0.00464076", "0.00488519", "0.00463903"]),
];
const headC = ["Trait", "#chrom", "pos", "ref", "alt", "rsids", "nearest_genes", "pval", "mlogp", "beta", "sebeta", "af_alt", "af_alt_cases", "af_alt_controls"];
const tableC = makeTable(headC, ex, [1209, 820, 736, 442, 442, 1367, 1262, 999, 1052, 1104, 999, 1157, 1472, 1617],
  { right: [2, 7, 8, 9, 10, 11, 12, 13], size: 16 });

const section = { properties: landscape, children: [
  p([t("Table A4. ", { bold: true }), t("The four FinnGen DF13 GWAS summary statistics files.")], { keepNext: true }),
  panel("A. Columns (identical in all four files)", true), tableA,
  panel("B. Files"), tableB,
  panel("C. First two variants of each file"), tableC,
  note("Variants: rows read by LDSC munge_sumstats.py; cases and controls: FinnGen DF13 manifest. No INFO or per-variant N column, "
     + "so N = cases + controls. beta refers to alt, so alt was set as the effect allele (A1); swapping A1 and A2 would reverse "
     + "the sign of every genetic correlation. Panel C: same variants in each file, endpoint-specific effects; most have MAF < 1%."),
]};
module.exports = section;
if (require.main === module) {
  const doc = new Document({ styles: { default: { document: { run: { font: FONT, size: 22 } } } }, sections: [section] });
  Packer.toBuffer(doc).then(b => { fs.writeFileSync("Table_FinnGen_4_GWAS.docx", b); console.log("written"); });
}
