# Appendix tables and figures (Word)

Builds the thesis appendix (Figures A1–A8, Tables A1–A10) as a Word file with [docx](https://www.npmjs.com/package/docx).

```bash
npm install docx
node reproducibility/word_tables/make_appendix.js      # run from the repository root
```

Output: `fig/thesis/Thesis_Appendix.docx`. Each `make_table*.js` file is one table; `common.js` holds the shared table style.
Figure images are read from `fig/thesis/`.
