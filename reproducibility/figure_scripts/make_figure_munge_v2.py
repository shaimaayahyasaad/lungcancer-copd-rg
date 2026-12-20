"""Horizontal-funnel version of the 12 munge_sumstats.py steps (thesis Methods 2.2).
FinnGen lung cancer counts from the thesis munge log. 183 mm wide; fonts 6-8.5 pt; blue/teal palette."""
import cairosvg
from PIL import Image

MM = 72 / 25.4
W = 183 * MM
FONT = "Liberation Sans, Arial, Helvetica, sans-serif"
BLUE, TEAL, DTEAL, INK, MUTED, PALE = "#1F6FA8", "#2A9D8F", "#1D6F66", "#16324F", "#5C6B7A", "#E8F3F6"
out = []
def add(s): out.append(s)
def esc(s): return s.replace("&", "&amp;").replace("<", "&lt;").replace(">", "&gt;")
def txt(x, y, s, size=6.2, weight="normal", fill=INK, anchor="middle", raw=False):
    add(f'<text x="{x:.2f}" y="{y:.2f}" font-family="{FONT}" font-size="{size}" font-weight="{weight}" '
        f'fill="{fill}" text-anchor="{anchor}">{s if raw else esc(s)}</text>')
def sup(s, size): return f'<tspan dy="-{size*0.38:.2f}" font-size="{size*0.68:.2f}">{s}</tspan><tspan dy="{size*0.38:.2f}">\u200b</tspan>'

READ = 21325087
filt = [  # num, title, description lines, removed
    (1, "Read", ["Chunks of", "5 million rows"], None),
    (2, "Missing values", ["rsID, allele, p, beta", "or frequency missing"], 893442),
    (3, "INFO filter", ["INFO ≤ 0.9; no INFO", "column in FinnGen"], 0),
    (4, "MAF filter", ["MAF ≤ 1%; LD scores", "need common variants"], 11144485),
    (5, "p-value check", ["p ≤ 0 or p > 1"], 0),
    (6, "Allele filter", ["Indels and strand-", "ambiguous A/T, C/G"], 1942216),
    (7, "Duplicates", ["First row per", "rsID kept"], 4907),
]
rem, remaining = READ, []
for f in filt:
    if f[3]: rem -= f[3]
    remaining.append(rem)
assert remaining[-1] == 7340037

H = 494
add(f'<svg xmlns="http://www.w3.org/2000/svg" width="183mm" height="{H / MM:.1f}mm" viewBox="0 0 {W:.2f} {H}">')
add(f'<defs><linearGradient id="band" x1="0" x2="1" y1="0" y2="0"><stop offset="0" stop-color="{BLUE}"/>'
    f'<stop offset="1" stop-color="{TEAL}"/></linearGradient>'
    f'<marker id="ah" viewBox="0 0 10 10" refX="9.5" refY="5" markerWidth="4.6" markerHeight="4.6" markerUnits="userSpaceOnUse" orient="auto">'
    f'<path d="M0 0 L10 5 L0 10 z" fill="{MUTED}"/></marker></defs>')
add(f'<rect width="{W:.2f}" height="{H}" fill="#FFFFFF"/>')
txt(8, 13, "a", 9.5, "bold", INK, "start"); txt(19, 13, "LDSC munge_sumstats.py: the 12 steps", 8.5, "bold", INK, "start")
txt(19, 23, "Example: FinnGen DF13 lung cancer (C3_BRONCHUS_LUNG_WIDE). Band height is proportional to the variants remaining.",
    6.2, "normal", MUTED, "start")

# ---------- filtering funnel (steps 1-7) ----------
txt(8, 40, "FILTERING", 6.6, "bold", BLUE, "start")
X0, DX, BW = 50, 72, 34                 # centre of step 1, spacing, flat width at each step
CY, HMAX = 112, 104                     # band centre line and full height
xs = [X0 + i * DX for i in range(7)]
hs = [HMAX * r / READ for r in remaining]
top, bot = [], []
for i, (x, h) in enumerate(zip(xs, hs)):
    top.append((x - BW / 2, CY - h / 2, x + BW / 2, CY - h / 2))
    bot.append((x - BW / 2, CY + h / 2, x + BW / 2, CY + h / 2))
d = f"M {top[0][0]:.2f} {top[0][1]:.2f} L {top[0][2]:.2f} {top[0][3]:.2f}"
for i in range(1, 7):
    xa, ya = top[i - 1][2], top[i - 1][3]; xb, yb = top[i][0], top[i][1]; xm = (xa + xb) / 2
    d += f" C {xm:.2f} {ya:.2f} {xm:.2f} {yb:.2f} {xb:.2f} {yb:.2f} L {top[i][2]:.2f} {top[i][3]:.2f}"
d += f" L {bot[6][2]:.2f} {bot[6][3]:.2f} L {bot[6][0]:.2f} {bot[6][1]:.2f}"
for i in range(6, 0, -1):
    xa, ya = bot[i][0], bot[i][1]; xb, yb = bot[i - 1][2], bot[i - 1][3]; xm = (xa + xb) / 2
    d += f" C {xm:.2f} {ya:.2f} {xm:.2f} {yb:.2f} {xb:.2f} {yb:.2f} L {bot[i - 1][0]:.2f} {bot[i - 1][1]:.2f}"
add(f'<path d="{d} Z" fill="url(#band)"/>')

for i, (n, title, desc, removed) in enumerate(filt):
    x, h = xs[i], hs[i]
    # step marker above the band
    add(f'<circle cx="{x:.2f}" cy="49" r="6" fill="#FFFFFF" stroke="{BLUE}" stroke-width="0.9"/>')
    txt(x, 51.4, str(n), 6.6, "bold", BLUE)
    # remaining count inside / above band
    lab = f"{remaining[i]:,}"
    if h > 14:
        txt(x, CY + (0 if i == 6 else 2.3), lab, 6.0, "bold", "#FFFFFF")
        if i == 6:
            txt(x, CY + 7.5, "34.4% kept", 5.6, "normal", "#FFFFFF")
    else:
        txt(x, CY - h / 2 - 3, lab, 6.0, "bold", INK)
    # removed count below band
    yb = CY + HMAX / 2 + 13
    if removed is None:
        txt(x, yb, "start", 6.0, "normal", MUTED)
    elif removed == 0:
        txt(x, yb, "−0", 6.6, "bold", "#9AA6B2")
    else:
        add(f'<path d="M {x:.2f} {CY + h / 2 + 2:.2f} L {x:.2f} {yb - 8:.2f}" stroke="{TEAL}" stroke-width="0.7" '
            f'stroke-dasharray="1.6 1.3" marker-end="url(#ah)"/>')
        txt(x, yb, f"−{removed:,}", 6.6, "bold", DTEAL)
    # step title and description
    txt(x, yb + 11, title, 6.4, "bold", INK)
    for j, l in enumerate(desc):
        txt(x, yb + 18.5 + j * 6.8, l, 5.7, "normal", MUTED)

# ---------- conversion row (steps 8-12) ----------
yc = 236
add(f'<line x1="8" x2="{W-8:.2f}" y1="{yc-22}" y2="{yc-22}" stroke="#D5DDE3" stroke-width="0.6"/>')
txt(8, yc - 7, "CONVERSION AND OUTPUT", 6.6, "bold", TEAL, "start")
txt(112, yc - 7, "applied to the 7,340,037 SNPs that passed filtering", 6.0, "normal", MUTED, "start")
conv = [(8, "Sample size", ["N = cases + controls", "10,304 + 372,159 = 382,463"]),
        (9, "Sanity check", ["median beta ≈ 0", "passes"]),
        (10, "Z-score", None),
        (11, "Write", ["SNP, A1, A2, Z, N", "7,340,037 SNPs"]),
        (12, "Summary", ["mean χ² = 1.162", "> 1: association signal"])]
cw, ch, notch = 98, 24, 7
for k, (n, title, lines) in enumerate(conv):
    x = 8 + k * (cw + 4)
    pts = [(x, yc), (x + cw - notch, yc), (x + cw, yc + ch / 2), (x + cw - notch, yc + ch), (x, yc + ch)]
    if k: pts.append((x + notch, yc + ch / 2))
    shade = ["#1F6FA8", "#2380A6", "#2790A0", "#2A9D8F", "#1D6F66"][k]
    add('<polygon points="' + " ".join(f"{a:.2f},{b:.2f}" for a, b in pts) + f'" fill="{shade}"/>')
    tx = x + (notch + 6 if k else 7)
    add(f'<circle cx="{tx + 4:.2f}" cy="{yc + ch / 2:.2f}" r="5" fill="#FFFFFF"/>')
    txt(tx + 4, yc + ch / 2 + 2.3, str(n), 6.0, "bold", shade)
    txt(tx + 12, yc + ch / 2 + 2.4, title, 6.8, "bold", "#FFFFFF", "start")
    if lines:
        for j, l in enumerate(lines):
            txt(x + cw / 2 - 2, yc + ch + 11 + j * 7.4, l, 6.0, "bold" if j == 1 else "normal", INK if j == 1 else MUTED)
    else:
        s = 6.0
        txt(x + cw / 2 - 33, yc + ch + 11, "Z = sign(β) × |Φ" + '<tspan dy="-2.2" font-size="4.2">−1</tspan><tspan dy="2.2">(p/2)|</tspan>', s, "normal", MUTED, "start", raw=True)
        txt(x + cw / 2 - 2, yc + ch + 18.4, "signed Z per SNP", s, "bold", INK)

# ===================== panel b: column mapping =====================
yb = 318
add(f'<line x1="8" x2="{W-8:.2f}" y1="{yb-14}" y2="{yb-14}" stroke="#D5DDE3" stroke-width="0.6"/>')
txt(8, yb, "b", 9.5, "bold", INK, "start"); txt(19, yb, "Column mapping", 8.0, "bold", INK, "start")
rows_b = [("SNP", "rsids", "RSID"), ("A1 (effect allele)", "alt", "EFFECT_ALLELE"),
          ("A2 (other allele)", "ref", "OTHER_ALLELE"), ("Z (from p-value)", "pval", "P"),
          ("Sign of Z", "beta", "BETA"), ("MAF filter", "af_alt", "AF_1000G"), ("N", "cases + controls", "N")]
bx, bwid = 8, 200
cxs = [bx + 6, bx + 76, bx + 132]
yh = yb + 9
add(f'<rect x="{bx}" y="{yh:.2f}" width="{bwid}" height="12" rx="2" fill="{BLUE}"/>')
for c, h in enumerate(["LDSC field", "FinnGen DF13", "GSCAN 2022"]):
    txt(cxs[c], yh + 8.2, h, 6.3, "bold", "#FFFFFF", "start")
MONO = "Liberation Mono, Courier New, monospace"
for r, row in enumerate(rows_b):
    y = yh + 12 + r * 11
    if r % 2 == 0:
        add(f'<rect x="{bx}" y="{y:.2f}" width="{bwid}" height="11" fill="{PALE}"/>')
    for c, v in enumerate(row):
        mono = c > 0 and v != "cases + controls"
        add(f'<text x="{cxs[c]}" y="{y + 7.6:.2f}" font-family="{MONO if mono else FONT}" font-size="6.1" '
            f'font-weight="{"bold" if c == 0 else "normal"}" fill="{INK if c == 0 else DTEAL}">{esc(v)}</text>')

# ===================== panel c: result for the six GWAS =====================
xc = 222
txt(xc, yb, "c", 9.5, "bold", INK, "start"); txt(xc + 11, yb, "Result for the six GWAS", 8.0, "bold", INK, "start")
data = [("Lung cancer", "FinnGen", 21325087, 7340037, 1.162), ("NSCLC", "FinnGen", 21325006, 7339901, 1.122),
        ("COPD", "FinnGen", 21326060, 7340751, 1.416), ("Smoking dependency", "FinnGen", 21327006, 7340444, 1.082),
        ("Smoking initiation", "GSCAN", 13595219, 6964167, 2.162), ("Cigarettes per day", "GSCAN", 13763312, 6932783, 1.479)]
MAXN = 21327006
fx0, fx1, fhmax = xc + 92, xc + 156, 17      # mini-funnel from read (left) to kept (right)
txt(xc, yh + 8.2, "GWAS", 6.0, "bold", MUTED, "start")
txt(fx0, yh + 8.2, "read", 6.0, "bold", MUTED, "start")
txt(fx1, yh + 8.2, "kept", 6.0, "bold", MUTED, "end")
txt(fx1 + 46, yh + 8.2, "kept %", 6.0, "bold", MUTED, "end")
txt(W - 8, yh + 8.2, "mean χ²", 6.0, "bold", MUTED, "end")
for r, (t, src, rd, kp, chi) in enumerate(data):
    yc0 = yh + 23 + r * 20
    h0, h1 = fhmax * rd / MAXN, fhmax * kp / MAXN
    xm = (fx0 + fx1) / 2
    d = (f"M {fx0} {yc0 - h0/2:.2f} C {xm:.2f} {yc0 - h0/2:.2f} {xm:.2f} {yc0 - h1/2:.2f} {fx1} {yc0 - h1/2:.2f} "
         f"L {fx1} {yc0 + h1/2:.2f} C {xm:.2f} {yc0 + h1/2:.2f} {xm:.2f} {yc0 + h0/2:.2f} {fx0} {yc0 + h0/2:.2f} Z")
    add(f'<path d="{d}" fill="url(#band)"/>')
    txt(xc, yc0 + 0.2, t, 6.3, "bold", INK, "start")
    txt(xc, yc0 + 7.2, src, 5.6, "normal", MUTED, "start")
    txt(fx0 - 2, yc0 + 2.2, f"{rd/1e6:.1f} M", 5.8, "normal", MUTED, "end")
    txt(fx1 + 2, yc0 + 2.2, f"{kp/1e6:.2f} M", 6.0, "bold", DTEAL, "start")
    txt(fx1 + 46, yc0 + 2.2, f"{100*kp/rd:.1f}%", 6.0, "normal", INK, "end")
    # chi2 lollipop-free: value with small bar scaled to 2.2
    bx0 = W - 66
    add(f'<rect x="{bx0:.2f}" y="{yc0 - 2.5:.2f}" width="{30 * (chi - 1) / 1.2:.2f}" height="5" rx="1.5" fill="{TEAL}"/>')
    txt(W - 8, yc0 + 2.2, f"{chi:.3f}", 6.0, "bold", INK, "end")
txt(xc, yh + 23 + 6 * 20 + 2, "Band height proportional to variants. Mean χ² > 1 indicates association signal (bar shows χ² − 1).",
    5.6, "normal", MUTED, "start")
txt(8, H - 6, "MAF, minor allele frequency; INFO, imputation quality; NSCLC, non-small cell lung cancer. "
    "Panel a: 21,325,087 − 893,442 − 11,144,485 − 1,942,216 − 4,907 = 7,340,037.", 5.7, "normal", MUTED, "start")
add("</svg>")
open("Figure_munge.svg", "w").write("\n".join(out))
cairosvg.svg2pdf(url="Figure_munge.svg", write_to="Figure_munge.pdf")
cairosvg.svg2png(url="Figure_munge.svg", write_to="Figure_munge.png", output_width=round(183 / 25.4 * 600))
im = Image.open("Figure_munge.png").convert("RGB")
im.save("Figure_munge.png", dpi=(600, 600)); im.save("Figure_munge.tif", dpi=(600, 600), compression="tiff_lzw")
im.resize((im.width * 2 // 5, im.height * 2 // 5)).save("munge_preview.png")
print(im.size)
