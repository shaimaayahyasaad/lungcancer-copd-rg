const fs = require("fs");
const { Document, Packer, Paragraph, TextRun, Table, TableRow, TableCell, WidthType, AlignmentType,
        BorderStyle, ShadingType, VerticalAlign, PageOrientation } = require("docx");

const FONT = "Times New Roman";
const line = { style: BorderStyle.SINGLE, size: 6, color: "000000" };
const none = { style: BorderStyle.NONE, size: 0, color: "FFFFFF" };
const head = ["Dataset", "Release / version", "Ancestry", "Content used", "Sample size", "Files downloaded", "Access", "Methods"];
const widths = [1500, 1900, 1550, 2550, 1900, 1900, 1758, 900];   // sum 13958 (A4 landscape, 1-inch margins)

const rows = [
  ["FinnGen", "Data freeze 13 (DF13), public summary statistics",
   "Finnish (European)",
   "GWAS of lung cancer, non-small cell lung cancer, COPD and smoking dependency (endpoint codes in Table A3); endpoint manifest",
   "3,508–25,466 cases and 372,159–494,818 controls per endpoint (Table A3)",
   "4 GWAS files (765–770 MB each; 21,325,006–21,327,006 variants) + manifest (0.8 MB)",
   "Public download (FinnGen Google Cloud bucket, release R13)", "2.1–2.6"],
  ["GSCAN", "2022 release, European ancestry, 23andMe excluded",
   "European",
   "GWAS of smoking initiation (SmkInit) and cigarettes per day (CigDay)",
   "N = 805,431 (SmkInit); N = 326,497 (CigDay)",
   "1 zip (1.4 GB) containing 2 GWAS files (269–272 MB; 13,595,219 and 13,763,312 variants)",
   "University of Minnesota DRUM, doi:10.13020/przg-dp88", "2.1–2.6"],
  ["Pan-UK Biobank LD scores", "ld_release, EUR, genome-wide",
   "European (UK Biobank)",
   "LD scores per SNP (rsID) and M_5_50 (number of SNPs with MAF > 5%)",
   "—",
   "2 files (13 MB)",
   "AWS Open Data; CC BY 4.0", "2.3–2.6"],
  ["Pan-UK Biobank phenotype manifest", "sumstats_release",
   "AFR, AMR, CSA, EAS, EUR, MID",
   "Case counts and quality-control status per phenotype and ancestry",
   "Lung cancer: 3,337 (phecode 165.1) and 3,048 (C34) EUR cases, no AFR cases; COPD: 112 (phecode 496) and 74 (J44) AFR cases (Table A6)",
   "1 file (1.4 MB)",
   "AWS Open Data; CC BY 4.0", "2.7"],
  ["NHGRI-EBI GWAS Catalog", "REST API v2, trait \"lung carcinoma\"; re-queried 19 December 2026, identical to the thesis query",
   "Published GWAS (mixed)",
   "Genome-wide significant (p ≤ 5 × 10⁻⁸) single-SNP lung carcinoma associations",
   "630 associations; 156 genome-wide significant variants from 24 studies (Table A7)",
   "Queried through the API (no bulk download)",
   "Public REST API", "2.8"],
  ["1000 Genomes Project", "GRCh38 biallelic SNV and indel release (20190312); sample panel (20130502)",
   "African: YRI, GWD, MSL, ESN, LWK; European: CEU, GBR, TSI",
   "Genotypes at the risk-variant positions (allele frequencies); genome-wide common SNPs (PCA, ADMIXTURE)",
   "800 individuals (503 African, 297 European; Table A8)",
   "Sample panel; genotypes streamed per chromosome over https (no full download)",
   "EBI FTP (public)", "2.8–2.9"],
];

const cell = (text, i, header, last) => new TableCell({
  width: { size: widths[i], type: WidthType.DXA }, verticalAlign: VerticalAlign.TOP,
  margins: { top: 50, bottom: 50, left: 70, right: 70 },
  shading: header ? { type: ShadingType.CLEAR, fill: "F2F2F2", color: "auto" } : undefined,
  borders: { top: header ? line : none, bottom: (header || last) ? line : { style: BorderStyle.SINGLE, size: 2, color: "BFBFBF" }, left: none, right: none },
  children: [new Paragraph({ children: [new TextRun({ text, bold: header || i === 0, font: FONT, size: 18 })] })],
});
const table = new Table({ width: { size: 13958, type: WidthType.DXA }, columnWidths: widths,
  rows: [new TableRow({ tableHeader: true, children: head.map((h, i) => cell(h, i, true, false)) }),
         ...rows.map((r, k) => new TableRow({ cantSplit: true, children: r.map((v, i) => cell(v, i, false, k === rows.length - 1)) }))] });

const t = (text, o = {}) => new TextRun({ text, font: FONT, size: o.size || 22, ...o });
const p = (runs, opts = {}) => new Paragraph({ spacing: { after: 120 }, ...opts, children: runs });
const section = {
    properties: { page: { size: { width: 11906, height: 16838, orientation: PageOrientation.LANDSCAPE },
                          margin: { top: 1440, bottom: 1440, left: 1440, right: 1440 } } },
    children: [
      p([t("Table A1. ", { bold: true }), t("Data sources used in the analysis.")], { keepNext: true }),
      table,
      p([t("All data are public summary-level or reference data; no individual-level data were accessed. File sizes are "
          + "compressed sizes; downloads were checked with a gzip integrity test and, for the GWAS files, by counting variants. "
          + "Cases and controls per FinnGen endpoint are given in Table A3. GSCAN reports total sample size rather than cases and "
          + "controls. The 1000 Genomes African sample count excludes NA18498, which is not in the GRCh38 release. "
          + "AFR, African; AMR, admixed American; CSA, Central/South Asian; EAS, East Asian; EUR, European; MID, Middle Eastern. "
          + "References: FinnGen, Kurki et al., Nature 613:508–518 (2023); GSCAN, Saunders et al., Nature 612:720–724 (2022); "
          + "Pan-UK Biobank, Karczewski et al., Nature Genetics 57:2408–2417 (2025); 1000 Genomes Project Consortium, Nature 526:68–74 (2015); "
          + "NHGRI-EBI GWAS Catalog, Sollis et al., Nucleic Acids Research 51:D977–D985 (2023).", { italics: true, size: 18 })], { spacing: { before: 120 } }),
    ],
};
module.exports = section;
if (require.main === module) {
  const doc = new Document({ styles: { default: { document: { run: { font: FONT, size: 22 } } } }, sections: [section] });
  Packer.toBuffer(doc).then(b => { fs.writeFileSync("Table_data_sources.docx", b); console.log("written"); });
}