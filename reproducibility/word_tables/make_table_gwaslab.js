// Table A10: GWASLab Manhattan/QQ summary for the six GWAS (HPC run 19 Dec 2026, GWASLab 4.2.3)
const fs = require("fs");
const { Document, Packer } = require("docx");
const { FONT, makeTable, t, p, panel, note, landscape } = require("./common.js");
const rows = [
  ["Lung cancer", "FinnGen DF13", "21,325,087", "1.086", "766", "10", "rs12914385", "15:78,606,381", "1.8 × 10⁻⁵⁴"],
  ["Non-small cell lung cancer", "FinnGen DF13", "21,325,006", "1.073", "629", "6", "rs12914385", "15:78,606,381", "1.2 × 10⁻⁴²"],
  ["COPD", "FinnGen DF13", "21,326,060", "1.176", "2,478", "33", "rs16969968", "15:78,590,583", "1.7 × 10⁻⁸⁶"],
  ["Smoking dependency", "FinnGen DF13", "21,327,005", "1.053", "76", "1", "rs7180002", "15:78,581,651", "1.5 × 10⁻¹¹"],
  ["Smoking initiation", "GSCAN 2022 EUR", "13,595,219", "1.483", "27,974", "335", "rs7127712", "11:113,003,881", "2.2 × 10⁻⁶⁵"],
  ["Cigarettes per day", "GSCAN 2022 EUR", "13,763,312", "1.232", "4,687", "54", "rs55853698", "15:78,565,597", "< 10⁻³⁰⁰ †"],
];
const table = makeTable(["GWAS", "Source", "Variants", "λGC", "Variants p < 5 × 10⁻⁸", "Lead loci",
                         "Top lead variant", "Position (chr:bp)", "p"], rows,
  [2500, 1700, 1600, 900, 1900, 1100, 1700, 1900, 1650], { right: [2, 3, 4, 5, 8], mono: [6], size: 16 });
const section = { properties: landscape, children: [
  p([t("Table A10. ", { bold: true }), t("Genome-wide association signal in the six input GWAS (GWASLab).")], { keepNext: true }),
  table,
  note("Computed with GWASLab 4.2.3 on the raw downloaded summary statistics (before munging): gl.Sumstats → basic_check() "
     + "(defaults; variants flagged, none removed) → get_lead() → plot_mqq(). λGC: median χ² of all variants divided by 0.4549. "
     + "Lead loci: the variant with the smallest p in each 500 kb window among variants with p < 5 × 10⁻⁸. Positions are GRCh38 "
     + "for FinnGen; GSCAN positions are as provided and also appear to be GRCh38 (the chr15 leads of both sources fall at 78.57–78.61 Mb). GWASLab read one fewer variant than LDSC for smoking "
     + "dependency (21,327,005 vs 21,327,006). † The p-value is at the floating-point limit (reported as 1.1 × 10⁻³⁰⁸); "
     + "the true value is smaller."),
]};
module.exports = section;
if (require.main === module) {
  const doc = new Document({ styles: { default: { document: { run: { font: FONT, size: 22 } } } }, sections: [section] });
  Packer.toBuffer(doc).then(b => { fs.writeFileSync("Table_GWAS_signal_GWASLab.docx", b); console.log("written"); });
}
