import numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
ev = np.loadtxt("results/popgen/pca.eigenval")   # run from the repository root
pct = 100 * ev / ev.sum(); cum = np.cumsum(pct)
print(np.round(pct, 2), np.round(cum, 1))
BLUE, TEAL, INK, MUTED, GRID = "#1F6FA8", "#2A9D8F", "#16324F", "#5C6B7A", "#E3E8EC"
plt.rcParams.update({"font.family": ["Liberation Sans", "DejaVu Sans"], "font.size": 7, "axes.edgecolor": MUTED,
    "axes.labelcolor": INK, "xtick.color": INK, "ytick.color": MUTED, "axes.linewidth": 0.6})
fig, (a, b) = plt.subplots(1, 2, figsize=(183/25.4, 65/25.4), gridspec_kw={"wspace": 0.3})
x = np.arange(1, 11)
a.bar(x, ev, 0.65, color=BLUE)
for i, v in enumerate(ev): a.text(x[i], v + 1.2, f"{v:.1f}", ha="center", fontsize=5.8, color=INK)
a.set_xticks(x); a.set_xticklabels([f"PC{i}" for i in x], fontsize=6.2); a.set_ylabel("Eigenvalue"); a.set_ylim(0, 92)
b.bar(x, pct, 0.65, color=TEAL)
for i, v in enumerate(pct): b.text(x[i], v + 1.2, f"{v:.1f}%", ha="center", fontsize=5.8, color=INK)
b.set_xticks(x); b.set_xticklabels([f"PC{i}" for i in x], fontsize=6.2); b.set_ylabel("% of variance in the top 10 PCs"); b.set_ylim(0, 92)
for ax, l in ((a, "a"), (b, "b")):
    for s in ("top", "right"): ax.spines[s].set_visible(False)
    ax.yaxis.grid(True, color=GRID, lw=0.5); ax.set_axisbelow(True)
    ax.text(-0.12, 1.04, l, transform=ax.transAxes, fontsize=9, fontweight="bold", color=INK)
fig.savefig("Figure_A3_PC_variance.png", dpi=600, bbox_inches="tight"); fig.savefig("Figure_A3_PC_variance.pdf", bbox_inches="tight")
fig.savefig("Figure_A3_PC_variance.tif", dpi=600, bbox_inches="tight", pil_kwargs={"compression": "tiff_lzw"})
