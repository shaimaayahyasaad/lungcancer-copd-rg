const fs = require("fs");
const { Document, Packer, Paragraph, TextRun, Table, TableRow, TableCell, WidthType, AlignmentType,
        BorderStyle, ShadingType, VerticalAlign } = require("docx");

const FONT = "Times New Roman";
const rows = [
  ["Lung cancer", "C3_BRONCHUS_LUNG_WIDE", "Primary lung cancer phenotype", "10,304", "372,159", "382,463", "2.69"],
  ["Non-small cell lung cancer", "C3_LUNG_NONSMALL_WIDE", "Histological subtype (sensitivity analysis)", "6,868", "372,159", "379,027", "1.81"],
  ["COPD", "J10_COPD", "Primary COPD phenotype", "25,466", "405,986", "431,452", "5.90"],
  ["Smoking dependency", "SMOKING_DEPEND", "Smoking liability within FinnGen", "3,508", "494,818", "498,326", "0.70"],
];
const head = ["Trait", "FinnGen DF13 endpoint", "Role in the analysis", "Cases", "Controls", "Total N", "Cases (%)"];
const widths = [1300, 2800, 1500, 800, 980, 900, 746];           // sum 9026 = A4 width minus 1-inch margins
const line = { style: BorderStyle.SINGLE, size: 6, color: "000000" };
const none = { style: BorderStyle.NONE, size: 0, color: "FFFFFF" };

const cell = (text, i, { header = false, last = false } = {}) => new TableCell({
  width: { size: widths[i], type: WidthType.DXA },
  verticalAlign: VerticalAlign.CENTER,
  margins: { top: 60, bottom: 60, left: 80, right: 80 },
  shading: header ? { type: ShadingType.CLEAR, fill: "F2F2F2", color: "auto" } : undefined,
  borders: { top: header ? line : none, bottom: (header || last) ? line : none, left: none, right: none },
  children: [new Paragraph({
    alignment: i >= 3 ? AlignmentType.RIGHT : AlignmentType.LEFT,
    children: [new TextRun({ text, bold: header, font: FONT, size: (i === 1 && !header) ? 18 : 20 })],
  })],
});

const table = new Table({
  width: { size: 9026, type: WidthType.DXA },
  columnWidths: widths,
  rows: [
    new TableRow({ tableHeader: true, children: head.map((h, i) => cell(h, i, { header: true })) }),
    ...rows.map((r, k) => new TableRow({ children: r.map((v, i) => cell(v, i, { last: k === rows.length - 1 })) })),
  ],
});

const p = (runs, opts = {}) => new Paragraph({ spacing: { after: 120 }, ...opts, children: runs });
const t = (text, o = {}) => new TextRun({ text, font: FONT, size: o.size || 22, ...o });

const section = {
    properties: { page: { margin: { top: 1440, bottom: 1440, left: 1440, right: 1440 } } },
    children: [
      p([t("Table A3. ", { bold: true }), t("FinnGen DF13 endpoints analysed.")], { keepNext: true }),
      table,
      p([t("Counts are from the FinnGen data freeze 13 (DF13) public release manifest (finngen_R13_manifest.tsv). "
          + "Total N = cases + controls, used as the sample size when processing the summary statistics with LDSC. "
          + "Lung cancer and non-small cell lung cancer share the same control group, and all four endpoints are drawn "
          + "from the same FinnGen participants, so their GWAS overlap in samples; LD score regression estimates this "
          + "overlap through the genetic covariance intercept. Endpoints are defined from national health registries and "
          + "ICD codes, not clinical review. All participants are Finnish (European ancestry).",
          { italics: true, size: 18 })], { spacing: { before: 120, after: 120 } }),
    ],
};
module.exports = section;
if (require.main === module) {
  const doc = new Document({ styles: { default: { document: { run: { font: FONT, size: 22 } } } }, sections: [section] });
  Packer.toBuffer(doc).then(b => { fs.writeFileSync("Table_FinnGen_DF13_endpoints.docx", b); console.log("written"); });
}