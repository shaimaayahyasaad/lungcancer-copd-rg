import re, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt, numpy as np
R = "results/"   # run from the repository root
traits = [("C3_BRONCHUS_LUNG_WIDE", "Lung cancer"), ("C3_LUNG_NONSMALL_WIDE", "Non-small cell\nlung cancer"),
          ("J10_COPD", "COPD"), ("SMOKING_DEPEND", "Smoking\ndependency")]
def grab(txt, key):
    m = re.search(key + r":\s*([\d.]+)(?:\s*\(([\d.]+)\))?", txt); return float(m.group(1)), (float(m.group(2)) if m.group(2) else None)
D = []
for k, lab in traits:
    t = open(R + f"h2_{k}.log").read()
    D.append(dict(lab=lab, chi=grab(t, r"Mean Chi\^2")[0], lam=grab(t, "Lambda GC")[0],
                  ic=grab(t, "Intercept")[0], ic_se=grab(t, "Intercept")[1], ra=grab(t, "Ratio")[0], ra_se=grab(t, "Ratio")[1]))
for d in D: print(d)
BLUE, TEAL, INK, MUTED, GRID = "#1F6FA8", "#2A9D8F", "#16324F", "#5C6B7A", "#E3E8EC"
plt.rcParams.update({"font.family": ["Liberation Sans", "DejaVu Sans"], "font.size": 7, "axes.edgecolor": MUTED,
    "axes.labelcolor": INK, "xtick.color": INK, "ytick.color": MUTED, "axes.linewidth": 0.6})
fig, (a, b) = plt.subplots(1, 2, figsize=(183/25.4, 72/25.4), gridspec_kw={"width_ratios": [1.35, 1], "wspace": 0.35})
x = np.arange(len(D)); w = 0.32
ic = [d["ic"] for d in D]; ics = [1.96*d["ic_se"] for d in D]; ch = [d["chi"] for d in D]
a.bar(x - w/2 - 0.01, np.array(ic) - 1, w, bottom=1, color=BLUE, label="LDSC intercept (95% CI)", yerr=ics, capsize=2,
      error_kw={"elinewidth": 0.7, "ecolor": INK, "capthick": 0.7})
a.bar(x + w/2 + 0.01, np.array(ch) - 1, w, bottom=1, color=TEAL, label="Mean χ²")
for i, d in enumerate(D):
    a.text(i - w/2 - 0.01, d["ic"] + 1.96*d["ic_se"] + 0.012, f'{d["ic"]:.3f}', ha="center", fontsize=5.8, color=INK)
    a.text(i + w/2 + 0.01, d["chi"] + 0.008, f'{d["chi"]:.3f}', ha="center", fontsize=5.8, color=INK)
a.axhline(1, color=MUTED, lw=0.6)
a.set_ylim(0.98, 1.52); a.set_xticks(x); a.set_xticklabels([d["lab"] for d in D], fontsize=6.3)
a.set_ylabel("Value (null = 1)"); a.legend(frameon=False, fontsize=6.3, loc="upper left")
a.yaxis.grid(True, color=GRID, lw=0.5); a.set_axisbelow(True)
ra = [d["ra"] for d in D]; ras = [1.96*d["ra_se"] for d in D]
b.errorbar(ra, x, xerr=ras, fmt="o", color=BLUE, ecolor=BLUE, elinewidth=0.9, capsize=2, ms=4.5)
for i, d in enumerate(D):
    b.text(d["ra"], i - 0.2, f'{d["ra"]:.2f}', ha="center", fontsize=5.8, color=INK)
b.set_yticks(x); b.set_yticklabels([d["lab"] for d in D], fontsize=6.3); b.set_ylim(len(D)-0.4, -0.6)
b.set_xlim(0, 1); b.set_xlabel("Ratio = (intercept − 1) / (mean χ² − 1)")
b.xaxis.grid(True, color=GRID, lw=0.5); b.set_axisbelow(True)
for ax, l in ((a, "a"), (b, "b")):
    for s in ("top", "right"): ax.spines[s].set_visible(False)
    ax.text(-0.13 if ax is a else -0.36, 1.04, l, transform=ax.transAxes, fontsize=9, fontweight="bold", color=INK)
fig.savefig("Figure_A2_LDSC_intercepts.png", dpi=600, bbox_inches="tight"); fig.savefig("Figure_A2_LDSC_intercepts.pdf", bbox_inches="tight")
fig.savefig("Figure_A2_LDSC_intercepts.tif", dpi=600, bbox_inches="tight", pil_kwargs={"compression": "tiff_lzw"})
