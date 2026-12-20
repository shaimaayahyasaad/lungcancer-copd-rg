// Shared helpers for the Chapter 2 tables (same style as Table 3 of the thesis)
const { Paragraph, TextRun, Table, TableRow, TableCell, WidthType, AlignmentType, BorderStyle,
        ShadingType, VerticalAlign, PageOrientation } = require("docx");
const FONT = "Times New Roman";
const line = { style: BorderStyle.SINGLE, size: 6, color: "000000" };
const thin = { style: BorderStyle.SINGLE, size: 2, color: "BFBFBF" };
const none = { style: BorderStyle.NONE, size: 0, color: "FFFFFF" };

function makeTable(head, rows, widths, { mono = [], right = [], bold0 = false, size = 18, rules = false } = {}) {
  const cell = (text, i, header, last) => new TableCell({
    width: { size: widths[i], type: WidthType.DXA }, verticalAlign: VerticalAlign.CENTER,
    margins: { top: 25, bottom: 25, left: 60, right: 60 },
    shading: header ? { type: ShadingType.CLEAR, fill: "F2F2F2", color: "auto" } : undefined,
    borders: { top: header ? line : none, bottom: (header || last) ? line : (rules ? thin : none), left: none, right: none },
    children: [new Paragraph({ alignment: right.includes(i) ? AlignmentType.RIGHT : AlignmentType.LEFT,
      children: [new TextRun({ text, bold: header || (bold0 && i === 0), size,
        font: (!header && mono.includes(i)) ? "Courier New" : FONT })] })],
  });
  return new Table({ width: { size: widths.reduce((a, b) => a + b, 0), type: WidthType.DXA }, columnWidths: widths,
    rows: [new TableRow({ tableHeader: true, children: head.map((h, i) => cell(h, i, true, false)) }),
           ...rows.map((r, k) => new TableRow({ cantSplit: true, children: r.map((v, i) => cell(v, i, false, k === rows.length - 1)) }))] });
}
const t = (text, o = {}) => new TextRun({ text, font: FONT, size: o.size || 22, ...o });
const p = (runs, opts = {}) => new Paragraph({ spacing: { after: 120 }, ...opts, children: runs });
const panel = (text, first = false) => p([t(text, { bold: true, size: 20 })], { keepNext: true, spacing: { before: first ? 40 : 160, after: 40 } });
const note = (text) => p([t(text, { italics: true, size: 18 })], { spacing: { before: 120 } });
const landscape = { page: { size: { width: 11906, height: 16838, orientation: PageOrientation.LANDSCAPE },
                            margin: { top: 1080, bottom: 1080, left: 1080, right: 1080 } } };
module.exports = { FONT, makeTable, t, p, panel, note, landscape };
