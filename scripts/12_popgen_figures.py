#!/usr/bin/env python
"""PCA and ADMIXTURE figure for the 1000 Genomes African and European samples.

Reads:
  results/popgen/pca.eigenvec, results/popgen/pca.eigenval   (plink2 --pca)
  results/popgen/admixture/pruned.<K>.Q, cv_errors.txt         (ADMIXTURE)
  data/popgen/pruned.fam                                       (sample order for ADMIXTURE)
  data/1kg/panel.tsv                                           (sample -> population)
Writes fig/paper/Figure4_population_structure.pdf/.png
Run from the project root in the ldsc environment:  python scripts/12_popgen_figures.py
"""
import glob, os, re, logging, warnings
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

logging.getLogger("matplotlib.font_manager").setLevel(logging.ERROR)
warnings.filterwarnings("ignore")
os.makedirs("fig/paper", exist_ok=True)
MM = 1 / 25.4
INK, INK2, RULE = "#111111", "#4d4d4d", "#d9d9d9"
plt.rcParams.update({
    "font.family": "sans-serif", "font.sans-serif": ["Arial", "Helvetica", "Liberation Sans", "DejaVu Sans"],
    "font.size": 7, "axes.labelsize": 7, "xtick.labelsize": 6.5, "ytick.labelsize": 6.5, "legend.fontsize": 6,
    "axes.linewidth": 0.5, "xtick.major.width": 0.5, "ytick.major.width": 0.5, "xtick.major.size": 2.5,
    "ytick.major.size": 2.5, "axes.spines.top": False, "axes.spines.right": False,
    "pdf.fonttype": 42, "savefig.dpi": 600})

AFR = ["YRI", "ESN", "GWD", "MSL", "LWK"]   # West African (Nigeria x2, Gambia, Sierra Leone), then East African (Kenya)
EUR = ["CEU", "GBR", "TSI"]
ORDER = AFR + EUR
# Two colour families (African = warm, European = cool) with distinct markers, so identity never rests on colour alone.
STYLE = {"YRI": ("#b34a1e", "o"), "ESN": ("#eb6834", "s"), "GWD": ("#d9a400", "^"), "MSL": ("#8c5a00", "D"),
         "LWK": ("#e87ba4", "v"), "CEU": ("#2a78d6", "o"), "GBR": ("#1b4f8f", "s"), "TSI": ("#1baf7a", "^")}
COMP = ["#2a78d6", "#eb6834", "#1baf7a", "#eda100", "#e87ba4", "#6250d6"]
NAMES = {"YRI": "Yoruba, Nigeria", "ESN": "Esan, Nigeria", "GWD": "Gambian", "MSL": "Mende, Sierra Leone",
         "LWK": "Luhya, Kenya", "CEU": "Utah (N/W European)", "GBR": "British", "TSI": "Toscani, Italy"}

panel = pd.read_csv("data/1kg/panel.tsv", sep=r"\s+")[["sample", "pop"]]

# ---------------------------------------------------------------- PCA
ev = pd.read_csv("results/popgen/pca.eigenvec", sep=r"\s+")
ev.columns = [c.lstrip("#") for c in ev.columns]
ev = ev.merge(panel, left_on="IID", right_on="sample")
eigval = np.loadtxt("results/popgen/pca.eigenval")
# Proportion of variance among the computed components (plink2 does not report total variance).
pct = 100 * eigval / eigval.sum()

# ---------------------------------------------------------------- ADMIXTURE
fam = pd.read_csv("data/popgen/pruned.fam", sep=r"\s+", header=None).iloc[:, :2]
fam.columns = ["FID", "IID"]
fam = fam.merge(panel, left_on="IID", right_on="sample", how="left")
Qs = {}
for f in sorted(glob.glob("results/popgen/admixture/pruned.*.Q")):
    K = int(re.search(r"pruned\.(\d+)\.Q", f).group(1))
    Qs[K] = np.loadtxt(f)
cv = {}
if os.path.exists("results/popgen/admixture/cv_errors.txt"):
    for l in open("results/popgen/admixture/cv_errors.txt"):
        m = re.search(r"K=(\d+)\):\s*([\d.]+)", l)
        if m:
            cv[int(m.group(1))] = float(m.group(2))

# Align component colours across K: each new K's columns are matched to the previous K's by correlation.
aligned, prev = {}, None
for K in sorted(Qs):
    Q = Qs[K]
    if prev is None:
        perm = list(range(K))
    else:
        corr = np.corrcoef(prev.T, Q.T)[:prev.shape[1], prev.shape[1]:]
        perm, used = [None] * K, set()
        for i in np.argsort(-corr.max(axis=1)):
            j = max((j for j in range(K) if j not in used), key=lambda j: corr[i, j])
            perm[i] = j; used.add(j)
        rest = [j for j in range(K) if j not in used]
        perm = [p for p in perm if p is not None] + rest
    aligned[K] = Q[:, perm]
    prev = aligned[K]

# Sample order: by population (ORDER), then by the population's main component.
fam["pop_rank"] = fam["pop"].map({p: i for i, p in enumerate(ORDER)})
if Qs:
    Kmax = max(aligned)
    main = {p: aligned[Kmax][(fam["pop"] == p).values].mean(axis=0).argmax() for p in ORDER}
    fam["sortkey"] = [-aligned[Kmax][i, main[p]] if p in main else 0 for i, p in enumerate(fam["pop"])]
else:
    fam["sortkey"] = 0
order = fam.sort_values(["pop_rank", "sortkey"]).index.values

# ---------------------------------------------------------------- figure
Ks = sorted(aligned)
fig = plt.figure(figsize=(183 * MM, (70 + 14 * len(Ks)) * MM))
gs = fig.add_gridspec(2, 3, height_ratios=[1, 0.22 * max(len(Ks), 1) + 0.25], width_ratios=[1, 1, 0.75],
                      hspace=0.45, wspace=0.45)

def scatter(ax, a, b, letter):
    for p in ORDER:
        d = ev[ev["pop"] == p]
        col, mk = STYLE[p]
        ax.scatter(d[f"PC{a}"], d[f"PC{b}"], s=6, color=col, marker=mk, lw=0, alpha=0.85)
    ax.set_xlabel(f"PC{a} ({pct[a-1]:.1f}% of top-10 PC variance)")
    ax.set_ylabel(f"PC{b} ({pct[b-1]:.1f}%)")
    ax.text(-0.18, 1.02, letter, transform=ax.transAxes, fontsize=8, fontweight="bold", va="bottom")

scatter(fig.add_subplot(gs[0, 0]), 1, 2, "a")
scatter(fig.add_subplot(gs[0, 1]), 1, 3, "b")
lax = fig.add_subplot(gs[0, 2]); lax.axis("off")
mk = lambda p: Line2D([0], [0], marker=STYLE[p][1], color="w", markerfacecolor=STYLE[p][0], markersize=4.5,
                       label=f"{p}  {NAMES[p]}")
hdr = lambda t: Line2D([], [], color="none", label=t)
# One legend with two group headers, so the groups can never overlap.
leg = lax.legend(handles=[hdr("African")] + [mk(p) for p in AFR] + [hdr("European")] + [mk(p) for p in EUR],
                 loc="upper left", bbox_to_anchor=(0, 1.0), frameon=False, handletextpad=0.3, labelspacing=0.55)
for t in leg.get_texts():
    if t.get_text() in ("African", "European"):
        t.set_fontweight("bold"); t.set_x(t.get_position()[0])

if Ks:
    sub = gs[1, :].subgridspec(len(Ks), 2, width_ratios=[1, 0.16], hspace=0.12, wspace=0.08)
    for r, K in enumerate(Ks):
        ax = fig.add_subplot(sub[r, 0])
        Q = aligned[K][order]
        bottom = np.zeros(len(order))
        for k in range(K):
            ax.bar(np.arange(len(order)), Q[:, k], bottom=bottom, width=1.0, color=COMP[k % len(COMP)], lw=0)
            bottom += Q[:, k]
        ax.set_xlim(-0.5, len(order) - 0.5); ax.set_ylim(0, 1)
        ax.set_yticks([]); ax.set_xticks([])
        for s in ax.spines.values():
            s.set_visible(False)
        ax.set_ylabel(f"K={K}", rotation=0, ha="right", va="center", fontsize=6.5, labelpad=4)
        pops = fam.loc[order, "pop"].values
        for p in ORDER:
            idx = np.where(pops == p)[0]
            if len(idx) == 0:
                continue
            ax.axvline(idx[-1] + 0.5, color="white", lw=0.8)
            if r == len(Ks) - 1:
                ax.text(idx.mean(), -0.12, p, ha="center", va="top", fontsize=6.5, transform=ax.get_xaxis_transform())
        if r == 0:
            ax.text(-0.06, 1.15, "c", transform=ax.transAxes, fontsize=8, fontweight="bold", va="bottom")
    if cv:
        ax = fig.add_subplot(sub[:, 1])
        ks = sorted(cv)
        ax.plot([cv[k] for k in ks], ks, "-o", color=INK2, ms=3, lw=0.8)
        best = min(cv, key=cv.get)
        ax.plot(cv[best], best, "o", color="#eb6834", ms=4)
        ax.set_ylim(max(ks) + 0.5, min(ks) - 0.5); ax.set_yticks(ks); ax.set_yticklabels([])
        ax.set_xlabel("CV error"); ax.tick_params(axis="x", labelsize=5.5)
        ax.text(-0.15, 1.0 + 0.15 / len(Ks), "d", transform=ax.transAxes, fontsize=8, fontweight="bold", va="bottom")

fig.savefig("fig/paper/Figure4_population_structure.pdf", bbox_inches="tight")
fig.savefig("fig/paper/Figure4_population_structure.png", bbox_inches="tight")
print("wrote fig/paper/Figure4_population_structure.pdf/.png")
print("Samples in PCA:", len(ev), "| ADMIXTURE K:", Ks, "| CV errors:", cv)
