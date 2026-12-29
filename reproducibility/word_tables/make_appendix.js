const fs = require("fs");
const { Document, Packer, Paragraph, TextRun, ImageRun, AlignmentType, PageBreak, HeadingLevel } = require("docx");
const { t, p } = require("./common.js");
const F = "Times New Roman";
const W = 605;
const portrait = { page: { size: { width: 11906, height: 16838 }, margin: { top: 1134, bottom: 1134, left: 1134, right: 1134 } } };
const H = (txt, lvl) => new Paragraph({ heading: lvl, spacing: { after: 160 }, keepNext: true,
  children: [new TextRun({ text: txt, font: F, bold: true, size: lvl === HeadingLevel.HEADING_1 ? 32 : 26 })] });
const brk = () => new Paragraph({ children: [new PageBreak()] });
const img = (file, w, h) => new Paragraph({ alignment: AlignmentType.CENTER, keepNext: true, spacing: { after: 80 },
  children: [new ImageRun({ type: "png", data: fs.readFileSync(file), transformation: { width: W, height: Math.round(W * h / w) },
    altText: { title: file, description: file, name: file } })] });
const cap = (label, text) => p([t(label, { bold: true, size: 20 }), t(text, { size: 20 })], { spacing: { after: 120 } });
const ph = (label, text, note) => [cap(label, text),
  p([t("[" + note + "]", { italics: true, size: 20, color: "8A98A6" })], { spacing: { after: 200 } })];

const figs = [
  ["fig", "fig/thesis/Figure_munge.png", 4323, 4117, "Figure A1. Summary-statistics processing (variant quality control) with LDSC munge_sumstats.py. ",
   "(a) The 12 processing steps for the FinnGen DF13 lung cancer GWAS; band height is proportional to the variants remaining after each filtering step. (b) Mapping of input columns to LDSC fields for FinnGen DF13 and GSCAN 2022. (c) Variants read and kept, and mean χ², for the six GWAS."],
  ["fig", "fig/thesis/Figure_A2_LDSC_intercepts.png", 3738, 1737, "Figure A2. LDSC intercepts and mean χ² for the four FinnGen endpoints. ",
   "(a) LDSC intercept (with 95% confidence interval) and mean χ² over the 1,066,399 harmonised SNPs; 1 is the value expected without inflation. (b) Ratio = (intercept − 1)/(mean χ² − 1), the share of inflation in mean χ² attributed to confounding or other non-polygenic sources rather than polygenic signal, with 95% confidence interval. Source: results/h2_*.log."],
  ["fig", "fig/thesis/Figure_A3_PC_variance.png", 3681, 1510, "Figure A3. Variance explained by the individual-level principal components. ",
   "PCA of 800 individuals (503 African, 297 European) from 1000 Genomes GRCh38 using 403,146 LD-pruned SNPs (PLINK 2). (a) Eigenvalues of PC1–PC10. (b) Share of the variance in the top 10 PCs; PC1 (82.0%) separates African from European samples. Individual PC coordinates are shown in Figure 3.4. Source: results/popgen/pca.eigenval."],
  ["fig", "fig/thesis/Figure_pipeline.png", 4323, 2433, "Figure A4. Detailed analysis pipeline. ",
   "Data sources (white), processing steps (blue) and analyses (teal) for the three questions: genetic overlap between lung cancer and COPD, availability of data outside European populations, and population differences in lung cancer risk-variant frequencies."],
  ["fig", "fig/thesis/Figure_munge_funnel.png", 4323, 2601, "Figure A5. The 12 processing steps of LDSC munge_sumstats.py. ",
   "Shown for the FinnGen DF13 lung cancer GWAS. Band height is proportional to the variants remaining after each filtering step (1–7); conversion and output steps (8–12) are applied to the 7,340,037 retained SNPs (34.4% of 21,325,087 read)."],
  ["fig", "fig/thesis/Figure_Manhattan_6GWAS_draft.png", 5080, 3670, "Figure A6. Manhattan and QQ plots of the six input GWAS. ",
   "(a) Lung cancer, (b) non-small cell lung cancer, (c) COPD, (d) smoking dependency (FinnGen DF13); (e) smoking initiation, (f) cigarettes per day (GSCAN 2022, European ancestry, without 23andMe). Dashed line, p = 5 × 10⁻⁸; −log10(p) above 20 compressed 10-fold; variants with p > 0.01 not shown; λGC shown on each QQ plot. Generated with GWASLab 4.2.3 from the summary statistics before munging. [Draft image: replace with the gene-labelled six-panel version.]"],
  ["fig", "fig/thesis/gwaslab_mqq_COPD.png", 2462, 1163, "Figure A7. COPD Manhattan plot with nearest-gene labels and MAF-stratified QQ plot. ",
   "FinnGen DF13 COPD (25,466 cases, 405,986 controls). Red, the 15q25 locus; green, rs16969968. Dashed line, p = 5 × 10⁻⁸; −log10(p) above 20 compressed 10-fold. QQ plot stratified by minor allele frequency; λGC = 1.176. [Draft image: replace with the top-12-label version.]"],
  ["fig", "fig/thesis/gwaslab_region15q25_COPD.png", 2158, 1581, "Figure A8. Regional plot of the 15q25 locus (CHRNA5-A3-B4) for COPD. ",
   "chr15:78.34–78.84 Mb (GRCh38). Colour shows LD (r²) with the lead variant rs16969968 (triangle, p = 1.7 × 10⁻⁸⁶) in 1000 Genomes European samples, used as a proxy for Finnish LD. Blue line, recombination rate; lower panel, protein-coding genes (Ensembl release 109)."],
];
const figChildren = [H("Appendix", HeadingLevel.HEADING_1), H("A. Supplementary figures", HeadingLevel.HEADING_2)];
figs.forEach((f, i) => {
  if (f[0] === "fig") { figChildren.push(img(f[1], f[2], f[3]), cap(f[4], f[5])); }
  else { figChildren.push(...ph(f[1], f[2], f[3])); }
  if (i < figs.length - 1 && !(f[0] === "ph" && figs[i + 1][0] === "ph")) figChildren.push(brk());
});

// tables: A1, [A2 placeholder], A3..A10
const tA1 = require("./make_table3.js");
const a2 = require("./make_tableA2.js");
tA1.children.unshift(H("B. Supplementary tables", HeadingLevel.HEADING_2));
const sections = [{ properties: portrait, children: figChildren }, tA1, a2, require("./make_table.js"), require("./make_table_finngen.js"),
  require("./make_table_gscan.js"), ...require("./make_tables_567.js"), require("./make_table_munge.js"), require("./make_table_gwaslab.js")];
const doc = new Document({ styles: { default: { document: { run: { font: F, size: 22 } } } }, sections });
Packer.toBuffer(doc).then(b => { fs.writeFileSync("fig/thesis/Thesis_Appendix.docx", b); console.log("written"); });
