// Table A9: munge_sumstats.py results for the six GWAS (re-run 19 Dec 2026 vs thesis logs)
const fs = require("fs");
const { Document, Packer } = require("docx");
const { FONT, makeTable, t, p, panel, note, landscape } = require("./common.js");

// [label, read, missing, maf, notSNP, dup, lowN, written, chi2]  (re-run logs, 19 Dec 2026)
const D = [
  ["Lung cancer", "FinnGen", 21325087, 893442, 11144485, 1942216, 4907, null, 7340037, "1.162"],
  ["Non-small cell lung cancer", "FinnGen", 21325006, 893437, 11144568, 1942193, 4907, null, 7339901, "1.122"],
  ["COPD", "FinnGen", 21326060, 893536, 11144483, 1942382, 4908, null, 7340751, "1.416"],
  ["Smoking dependency", "FinnGen", 21327006, 893605, 11145664, 1942384, 4909, null, 7340444, "1.082"],
  ["Smoking initiation", "GSCAN", 13595219, 573, 4215681, 2254356, 7, 160435, 6964167, "2.162"],
  ["Cigarettes per day", "GSCAN", 13763312, 567, 4372910, 2263137, 3, 193912, 6932783, "1.479"],
];
const f = (n) => n === null ? "–" : n.toLocaleString("en-US");
for (const r of D) {   // arithmetic check: read − removed = written
  const rem = r.slice(3, 8).reduce((a, b) => a + (b || 0), 0);
  if (r[2] - rem !== r[8]) throw new Error("arithmetic mismatch for " + r[0]);
}
const rowsA = D.map(r => [r[0], r[1], f(r[2]), f(r[3]), f(r[4]), f(r[5]), f(r[6]), f(r[7]),
                          `${f(r[8])} (${(100 * r[8] / r[2]).toFixed(1)}%)`, r[9]]);
const tableA = makeTable(["GWAS", "Source", "Variants read", "Missing values", "MAF ≤ 1%", "Not SNP or strand-ambiguous",
                          "Duplicated rsID", "Low N", "SNPs written (% of read)", "Mean χ²"], rowsA,
  [2350, 950, 1500, 1250, 1450, 1500, 1050, 1000, 2000, 900], { right: [2, 3, 4, 5, 6, 7, 8, 9], size: 16 });

// Panel B: thesis vs rerun
const B = [
  ["Lung cancer", "21,325,087", "21,325,087", "7,340,037", "7,340,037", "1.162", "1.162", "Yes"],
  ["Non-small cell lung cancer", "21,325,006", "21,325,006", "7,339,901", "7,339,901", "1.122", "1.122", "Yes"],
  ["COPD", "21,326,060", "21,326,060", "7,340,751", "7,340,751", "1.416", "1.416", "Yes"],
  ["Smoking dependency", "21,327,006", "21,327,006", "7,340,444", "7,340,444", "1.082", "1.082", "Yes"],
  ["Smoking initiation", "13,595,219", "13,595,219", "6,964,167", "6,964,167", "2.162", "2.162", "Yes"],
  ["Cigarettes per day", "13,763,312", "13,763,312", "6,932,783", "6,932,783", "1.479", "1.479", "Yes"],
];
const tableB = makeTable(["GWAS", "Read (thesis)", "Read (re-run)", "Written (thesis)", "Written (re-run)",
                          "Mean χ² (thesis)", "Mean χ² (re-run)", "Identical"], B,
  [2600, 1700, 1700, 1750, 1750, 1550, 1550, 1350], { right: [1, 2, 3, 4, 5, 6, 7], size: 16 });

const section = { properties: landscape, children: [
  p([t("Table A9. ", { bold: true }), t("Processing of the six GWAS summary statistics with LDSC munge_sumstats.py.")], { keepNext: true }),
  panel("A. Variants removed at each filter", true), tableA,
  panel("B. Reproducibility: thesis logs versus independent re-run (19 December 2026)"), tableB,
  note("Filters are applied in the order shown. No variants were removed by the INFO ≤ 0.9 filter (neither source provides an "
     + "INFO column) or by the out-of-bounds p-value check, so these columns are omitted. Low N applies to GSCAN only (per-variant N): "
     + "variants with N below the 90th percentile of N divided by 1.5 were removed (thresholds 536,954 for smoking initiation and "
     + "217,665 for cigarettes per day). FinnGen N was set to cases + controls. For every GWAS, variants read minus variants removed "
     + "equals SNPs written. Mean χ² is over the SNPs written. All six GWAS are identical between the thesis logs and the re-run."),
]};
module.exports = section;
if (require.main === module) {
  const doc = new Document({ styles: { default: { document: { run: { font: FONT, size: 22 } } } }, sections: [section] });
  Packer.toBuffer(doc).then(b => { fs.writeFileSync("Table_munging_results.docx", b); console.log("written"); });
}
