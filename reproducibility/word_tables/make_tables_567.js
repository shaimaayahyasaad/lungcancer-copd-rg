// Tables X5 (Pan-UKB), X6 (GWAS Catalog), X7 (1000 Genomes)
const { PageOrientation } = require("docx");
const { makeTable, t, p, panel, note, landscape } = require("./common.js");
const portrait = { page: { size: { width: 11906, height: 16838, orientation: PageOrientation.PORTRAIT },
                           margin: { top: 1440, bottom: 1440, left: 1440, right: 1440 } } };   // content width 9026

// ---------------- X5: Pan-UK Biobank ----------------
const x5 = makeTable(
  ["Disease", "Definition", "Description", "African (AFR) cases", "European (EUR) cases", "Ancestry GWAS passing QC"],
  [["Lung cancer", "Phecode 165.1", "Cancer of bronchus; lung", "None", "3,337", "0"],
   ["Lung cancer", "ICD-10 C34", "Malignant neoplasm of bronchus and lung", "None", "3,048", "0"],
   ["COPD", "Phecode 496", "Chronic airway obstruction", "112", "14,310", "0"],
   ["COPD", "ICD-10 J44", "Other chronic obstructive pulmonary disease", "74", "11,536", "2 (CSA, EUR); AFR analysed but failed QC"]],
  [1100, 1150, 2100, 1150, 1250, 2276], { right: [3, 4], size: 18, rules: true });
const s5 = { properties: portrait, children: [
  p([t("Table A6. ", { bold: true }), t("Lung cancer and COPD in the Pan-UK Biobank, by ancestry.")], { keepNext: true }), x5,
  note("Source: Pan-UK Biobank phenotype manifest (phenotype_manifest.tsv.bgz). Cases are UK Biobank participants assigned to each "
     + "genetic ancestry group. \"None\": no cases reported for that ancestry. \"Ancestry GWAS passing QC\": number of ancestry groups "
     + "(of AFR, AMR, CSA, EAS, EUR, MID) whose GWAS for that phenotype passed Pan-UK Biobank quality control. For ICD-10 J44, GWAS "
     + "were run in African, Central/South Asian and European participants; the African analysis did not pass quality control. "
     + "AFR, African; CSA, Central/South Asian; EUR, European.")] };

// ---------------- X6: GWAS Catalog ----------------
const x6a = makeTable(["Selection step", "Re-run (19 Dec 2026)", "Thesis"],
  [["Lung carcinoma associations returned by the GWAS Catalog", "630", "630"],
   ["Single-SNP associations (one SNP–allele entry and one genomic location)", "552", "552"],
   ["p ≤ 5 × 10⁻⁸, autosomal, single-base risk allele, one row per variant (smallest p)", "156 variants, 24 studies", "156 variants, 24 studies"],
   ["Variants added to / removed from the Catalog since the thesis query", "0 / 0", "—"]],
  [5226, 1900, 1900], { right: [1, 2], size: 18, rules: true });
const x6b = makeTable(["rsid", "Risk allele", "Chr", "Position (GRCh38)", "p", "Study", "PubMed ID"],
  [["rs186507655", "A", "1", "1,351,675", "5 × 10⁻¹⁰", "GCST003588", "27197191"],
   ["rs71658797", "A", "1", "77,501,822", "3 × 10⁻¹¹", "GCST004748", "28604730"],
   ["rs34517439", "A", "1", "77,984,833", "2 × 10⁻¹⁰", "GCST004748", "28604730"],
   ["rs17391694", "T", "1", "78,157,942", "3 × 10⁻⁸", "GCST004748", "28604730"],
   ["rs202197044", "G", "2", "74,046,345", "4 × 10⁻⁸", "GCST90296660", "37167549"]],
  [1500, 1000, 600, 1600, 1150, 1700, 1476], { right: [2, 3, 4], size: 18 });
const s6 = { properties: portrait, children: [
  p([t("Table A7. ", { bold: true }), t("Lung carcinoma risk variants from the NHGRI-EBI GWAS Catalog.")], { keepNext: true }),
  panel("A. Variant selection", true), x6a,
  panel("B. First five of the 156 variants (ordered by chromosome and position)"), x6b,
  note("Query: GWAS Catalog REST API v2, trait \"lung carcinoma\". When several studies reported the same variant, the association with "
     + "the smallest p-value was kept. The risk allele is the allele reported as associated with lung cancer; its frequency in African "
     + "and European populations is analysed in Table A8. Re-running the query on 19 December 2026 returned exactly the thesis list.")] };

// ---------------- X7: 1000 Genomes ----------------
const x7a = makeTable(["Group", "Code", "Population", "Samples"],
  [["African", "ESN", "Esan in Nigeria", "99"], ["", "GWD", "Gambian in Western Division, The Gambia", "113"],
   ["", "LWK", "Luhya in Webuye, Kenya", "99"], ["", "MSL", "Mende in Sierra Leone", "85"],
   ["", "YRI", "Yoruba in Ibadan, Nigeria", "108"], ["", "", "African total (analysed)", "504 (503)"],
   ["European", "CEU", "Utah residents with Northern and Western European ancestry", "99"],
   ["", "GBR", "British in England and Scotland", "91"], ["", "TSI", "Toscani in Italy", "107"],
   ["", "", "European total", "297"]],
  [1400, 900, 5126, 1600], { right: [3], size: 18 });
const x7b = makeTable(["Sample", "Population", "Genotype", "Alleles", "Risk-allele (A) copies"],
  [["NA18486", "YRI", "0|0", "G/G", "0"], ["NA18488", "YRI", "0|0", "G/G", "0"], ["NA18489", "YRI", "0|0", "G/G", "0"],
   ["HG00096", "GBR", "1|0", "A/G", "1"], ["HG00097", "GBR", "0|1", "G/A", "1"], ["HG00099", "GBR", "0|1", "G/A", "1"]],
  [1700, 1600, 1600, 1600, 2526], { right: [4], size: 18 });
const x7c = makeTable(["", "YRI", "ESN", "GWD", "MSL", "LWK", "African pooled", "CEU", "GBR", "TSI", "European pooled"],
  [["Risk-allele (A) frequency", "0.0000", "0.0000", "0.0088", "0.0059", "0.0152", "0.0060", "0.3838", "0.2802", "0.3738", "0.3485"]],
  [1700, 640, 640, 640, 640, 640, 1003, 640, 640, 640, 1003], { right: [1, 2, 3, 4, 5, 6, 7, 8, 9, 10], size: 17 });
const s7 = { properties: portrait, children: [
  p([t("Table A8. ", { bold: true }), t("1000 Genomes Project populations and an example risk variant.")], { keepNext: true }),
  panel("A. Populations analysed", true), x7a,
  panel("B. Genotypes at rs16969968 (CHRNA5; chr15:78,590,583, G>A) in three Yoruba and three British individuals"), x7b,
  panel("C. Frequency of the rs16969968 lung cancer risk allele (A) in all 800 individuals"), x7c,
  note("Source: 1000 Genomes Project GRCh38 biallelic SNV and indel release (20190312) and sample panel (20130502). NA18498 (YRI) is "
     + "not in the GRCh38 release, so 503 African and 297 European individuals were analysed. Genotypes are phased (|); 0 is the "
     + "reference allele (G) and 1 the alternative allele (A). rs16969968-A is associated with lung cancer at p = 2 × 10⁻⁵⁴ "
     + "(GWAS Catalog study GCST90296660). Pooled frequencies are weighted by the number of individuals per population.")] };

module.exports = [s5, s6, s7];
