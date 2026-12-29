"""Clean-pipeline version of the data-source / workflow figure.
Three lanes (one per question), left-to-right: data -> processing -> analysis.
Final size 183 mm wide; units in points; fonts 6.2-8 pt. Navy/slate palette.
Numbers from the thesis results and the 19 Dec 2026 HPC checks."""
import cairosvg
from PIL import Image

MM = 72 / 25.4
W = 183 * MM
FONT = "Liberation Sans, Arial, Helvetica, sans-serif"
BLUE, TEAL, DTEAL, INK, MUTED, PALE = "#1F6FA8", "#2A9D8F", "#1D6F66", "#16324F", "#5C6B7A", "#E8F3F6"
NAVY, SLATE, GREY = DTEAL, BLUE, "#9DB4C4"
BAND = PALE
LW = 0.6
out = []
def add(s): out.append(s)
def esc(s): return s.replace("&", "&amp;").replace("<", "&lt;").replace(">", "&gt;")
def txt(x, y, s, size=6.4, weight="normal", fill=INK, anchor="start", extra=""):
    add(f'<text x="{x:.2f}" y="{y:.2f}" font-family="{FONT}" font-size="{size}" font-weight="{weight}" '
        f'fill="{fill}" text-anchor="{anchor}" {extra}>{esc(s)}</text>')

def cylinder(x, y, w=7, h=9, color=BLUE):
    e = 1.8
    add(f'<path d="M{x} {y+e} L{x} {y+h-e} A{w/2} {e} 0 0 0 {x+w} {y+h-e} L{x+w} {y+e}" fill="#FFFFFF" stroke="{color}" stroke-width="0.55"/>')
    add(f'<ellipse cx="{x+w/2}" cy="{y+e}" rx="{w/2}" ry="{e}" fill="#FFFFFF" stroke="{color}" stroke-width="0.55"/>')
    add(f'<path d="M{x} {y+h/2} A{w/2} {e} 0 0 0 {x+w} {y+h/2}" fill="none" stroke="{color}" stroke-width="0.45"/>')

def source(x, y, w, h, title, sub):
    add(f'<rect x="{x:.2f}" y="{y:.2f}" width="{w:.2f}" height="{h:.2f}" rx="4" fill="#FFFFFF" stroke="{GREY}" stroke-width="{LW}"/>')
    cylinder(x + 5, y + h / 2 - 4.5)
    txt(x + 16, y + h / 2 - 1, title, 6.9, "bold", INK)
    txt(x + 16, y + h / 2 + 7.2, sub, 6.0, "normal", MUTED)

def node(x, y, w, h, num, title, sub, fill):
    add(f'<rect x="{x:.2f}" y="{y:.2f}" width="{w:.2f}" height="{h:.2f}" rx="4" fill="{'url(#an)' if fill == NAVY else fill}"/>')
    add(f'<circle cx="{x + 8:.2f}" cy="{y + h / 2:.2f}" r="4.4" fill="#FFFFFF"/>')
    txt(x + 8, y + h / 2 + 2.2, str(num), 6.0, "bold", fill, "middle")
    txt(x + 16, y + h / 2 - 1, title, 6.9, "bold", "#FFFFFF")
    txt(x + 16, y + h / 2 + 7.2, sub, 6.0, "normal", "#E4F1F4")

def line(pts, arrow=True, dash=False, color="#8A98A6"):
    d = "M " + " L ".join(f"{a:.2f} {b:.2f}" for a, b in pts)
    add(f'<path d="{d}" fill="none" stroke="{color}" stroke-width="{LW}"'
        + (' stroke-dasharray="2.2 1.6"' if dash else "") + (' marker-end="url(#ah)"' if arrow else "") + "/>")

# ---- geometry ----
X_LANE = 4                           # lane band starts
X0, W0 = 30, 118                     # data
X1, W1 = 176, 108                    # processing 1
X2, W2 = 306, 92                     # processing 2
X3, W3 = 424, 90.7                   # analyses
NH = 26                              # node height
L1, L2, L3 = (24, 108), (138, 58), (202, 74)    # (y, height) of the three lanes
H = 292
add(f'<svg xmlns="http://www.w3.org/2000/svg" width="183mm" height="{H / MM:.1f}mm" viewBox="0 0 {W:.2f} {H}">')
add('<defs><marker id="ah" viewBox="0 0 10 10" refX="9.5" refY="5" markerWidth="5" markerHeight="5" '
    'markerUnits="userSpaceOnUse" orient="auto"><path d="M0 0 L10 5 L0 10 z" fill="#8A98A6"/></marker><linearGradient id="an" x1="0" x2="1" y1="0" y2="0"><stop offset="0" stop-color="#2A9D8F"/><stop offset="1" stop-color="#1D6F66"/></linearGradient></defs>')
add(f'<rect width="{W:.2f}" height="{H}" fill="#FFFFFF"/>')

# column headers
txt(X0, 13, "DATA", 7, "bold", MUTED)
txt(X1, 13, "PROCESSING", 7, "bold", SLATE)
txt(X3, 13, "ANALYSIS", 7, "bold", TEAL)

# lane bands with vertical labels
for (y, h), lab in [(L1, "Genetic overlap"), (L2, "Data availability"), (L3, "Population differences")]:
    add(f'<rect x="{X_LANE}" y="{y}" width="{W - 2 * X_LANE:.2f}" height="{h}" rx="5" fill="{BAND}"/>')
    cx, cy = X_LANE + 10, y + h / 2
    txt(cx, cy, lab, 6.3, "bold", DTEAL, "middle", f'transform="rotate(-90 {cx} {cy})" dominant-baseline="middle"')

# ---- Lane 1: genetic overlap ----
y = L1[0]
source(X0, y + 8, W0, NH, "FinnGen DF13", "4 GWAS · 3,508–25,466 cases")
source(X0, y + 41, W0, NH, "GSCAN 2022", "2 GWAS · N = 326,497–805,431")
source(X0, y + 74, W0, NH, "Pan-UK Biobank", "European LD scores")
qc_y = y + 25
node(X1, qc_y, W1, NH, 1, "Munging and QC", "6.9–7.3 million SNPs/trait", SLATE)
node(X2, qc_y, W2, NH, 2, "Harmonisation", "1,066,399 SNPs", SLATE)
a_y = [y + 8, y + 41, y + 74]
node(X3, a_y[0], W3, NH, 3, "SNP heritability", "LD score regression", NAVY)
node(X3, a_y[1], W3, NH, 4, "Genetic correlation", "Bivariate LDSC", NAVY)
node(X3, a_y[2], W3, NH, 5, "Beyond smoking", "Genomic SEM", NAVY)
xj = X0 + W0 + 13
line([(X0 + W0, y + 21), (xj, y + 21), (xj, qc_y + 9), (X1, qc_y + 9)])
line([(X0 + W0, y + 54), (xj, y + 54), (xj, qc_y + 17), (X1, qc_y + 17)])
line([(X1 + W1, qc_y + 13), (X2, qc_y + 13)])
xr = X2 + W2 / 2
line([(X0 + W0, y + 87), (xr, y + 87), (xr, qc_y + NH)])
xk = X2 + W2 + 13
line([(X2 + W2, qc_y + 13), (xk, qc_y + 13)], arrow=False)
line([(xk, a_y[0] + 13), (xk, a_y[2] + 13)], arrow=False)
for ay in a_y: line([(xk, ay + 13), (X3, ay + 13)])

# ---- Lane 2: data availability ----
y = L2[0]
source(X0, y + 16, W0, NH, "Pan-UK Biobank", "Cases by ancestry")
node(X3, y + 16, W3, NH, 6, "African-ancestry data", "0 AFR lung cancer cases", NAVY)
line([(X0 + W0, y + 29), (X3, y + 29)])

# ---- Lane 3: population differences ----
y = L3[0]
source(X0, y + 8, W0, NH, "GWAS Catalog", "630 lung carcinoma associations")
source(X0, y + 40, W0, NH, "1000 Genomes", "503 African · 297 European")
node(X1, y + 8, W1, NH, 7, "Risk-variant selection", "156 variants, 24 studies", SLATE)
node(X1, y + 40, W1, NH, 8, "Genotype QC", "403,146 LD-pruned SNPs", SLATE)
node(X3, y + 8, W3, NH, 9, "Risk-allele frequency", "137 variants, AFR vs EUR", NAVY)
node(X3, y + 40, W3, NH, 10, "Population structure", "PCA · ADMIXTURE", NAVY)
line([(X0 + W0, y + 21), (X1, y + 21)])
line([(X1 + W1, y + 17), (X3, y + 17)])
line([(X0 + W0, y + 53), (X1, y + 53)])
line([(X1 + W1, y + 53), (X3, y + 53)])
xg = X0 + W0 + 13
line([(xg, y + 53), (xg, y + 37), (X3 - 12, y + 37), (X3 - 12, y + 26), (X3, y + 26)], dash=True)

# legend
ly = H - 6
lx = X0
add(f'<rect x="{lx}" y="{ly - 6}" width="11" height="7" rx="1.5" fill="#FFFFFF" stroke="{GREY}" stroke-width="{LW}"/>'); txt(lx + 14, ly, "Data source", 6.2, "normal", MUTED); lx += 60
add(f'<rect x="{lx}" y="{ly - 6}" width="11" height="7" rx="1.5" fill="{SLATE}"/>'); txt(lx + 14, ly, "Processing", 6.2, "normal", MUTED); lx += 56
add(f'<rect x="{lx}" y="{ly - 6}" width="11" height="7" rx="1.5" fill="url(#an)"/>'); txt(lx + 14, ly, "Analysis", 6.2, "normal", MUTED); lx += 50
line([(lx, ly - 2.5), (lx + 16, ly - 2.5)], dash=True); txt(lx + 20, ly, "Genotypes at the 156 risk-variant positions", 6.2, "normal", MUTED)
add("</svg>")

open("Figure_pipeline.svg", "w").write("\n".join(out))
cairosvg.svg2pdf(url="Figure_pipeline.svg", write_to="Figure_pipeline.pdf")
cairosvg.svg2png(url="Figure_pipeline.svg", write_to="Figure_pipeline.png", output_width=round(183 / 25.4 * 600))
im = Image.open("Figure_pipeline.png").convert("RGB")
im.save("Figure_pipeline.png", dpi=(600, 600)); im.save("Figure_pipeline.tif", dpi=(600, 600), compression="tiff_lzw")
im.resize((im.width * 2 // 5, im.height * 2 // 5)).save("pipeline_preview.png")
print(im.size)
