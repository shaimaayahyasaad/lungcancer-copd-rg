#!/usr/bin/env python
"""05d_rg_heatmap.py - genetic correlation heatmap from the LDSC --rg logs.
Reads results/rgall_*.log (all 15 pairs, from 05c) and results/rg_*.log (the 8 thesis pairs, from 05).
Writes fig/Figure_rg_heatmap_all15.png/.pdf and results/rg_all15.tsv
Run from ~/thesis_rerun:  python scripts/05d_rg_heatmap.py
"""
import glob, re
import numpy as np, matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import TwoSlopeNorm
from scipy.stats import norm

LABEL = {"C3_BRONCHUS_LUNG_WIDE": "Lung cancer", "C3_LUNG_NONSMALL_WIDE": "NSCLC", "J10_COPD": "COPD",
         "SMOKING_DEPEND": "Smoking dependency", "GSCAN_SmkInit": "Smoking initiation", "GSCAN_CigDay": "Cigarettes per day"}
T = list(LABEL.values())


def read_rg(pattern):
    out = {}
    for f in sorted(glob.glob(pattern)):
        lines = open(f).read().split("Summary of Genetic Correlation Results")[-1].strip().splitlines()
        head = lines[0].split()
        for ln in lines[1:]:
            v = ln.split()
            if len(v) != len(head):
                break
            d = dict(zip(head, v))
            a = LABEL[re.search(r"munged/(.+?)\.harm", d["p1"]).group(1)]
            b = LABEL[re.search(r"munged/(.+?)\.harm", d["p2"]).group(1)]
            out[(a, b)] = (float(d["rg"]), float(d["se"]))
    return out


R = read_rg("results/rgall_*.log")
THESIS = {frozenset(k) for k in read_rg("results/rg_*.log")}
print(f"{len(R)} pairs read; {len(THESIS)} are thesis pairs")
with open("results/rg_all15.tsv", "w") as fh:
    fh.write("trait1\ttrait2\trg\tse\tz\tp\tin_thesis\n")
    for (a, b), (rg, se) in R.items():
        fh.write(f"{a}\t{b}\t{rg}\t{se}\t{rg/se:.2f}\t{2*norm.sf(abs(rg/se)):.2e}\t{frozenset((a, b)) in THESIS}\n")
        print(f"{a:20s} {b:20s} rg {rg:.4f} (SE {se:.4f})  {'thesis' if frozenset((a, b)) in THESIS else 'new'}")

n = len(T); M = np.full((n, n), np.nan); P = np.full((n, n), np.nan)
for (a, b), (rg, se) in R.items():
    i, j = T.index(a), T.index(b)
    for x, y in ((i, j), (j, i)):
        M[x, y] = rg; P[x, y] = 2 * norm.sf(abs(rg / se))
bonf = 0.05 / len(R)
plt.rcParams.update({"font.family": ["DejaVu Sans"], "font.size": 11})
INK, GREY = "#16324F", "#9AA5B1"
fig, ax = plt.subplots(figsize=(8.6, 7.4))
cmap = plt.get_cmap("RdBu_r"); nm = TwoSlopeNorm(vmin=-1, vcenter=0, vmax=1)
for i in range(n):
    for j in range(i):
        if np.isnan(M[i, j]):
            ax.add_patch(plt.Rectangle((j - .5, i - .5), 1, 1, fc="#F3F4F6", ec="white", lw=2))
            ax.text(j, i, "not\nestimated", ha="center", va="center", fontsize=8, color=GREY)
            continue
        ax.add_patch(plt.Rectangle((j - .5, i - .5), 1, 1, fc=cmap(nm(np.clip(M[i, j], -1, 1))), ec="white", lw=2))
        if frozenset((T[i], T[j])) not in THESIS:
            ax.add_patch(plt.Rectangle((j - .44, i - .44), .88, .88, fc="none", ec="white", lw=1.4, ls=(0, (3, 2))))
        star = "***" if P[i, j] < bonf else ("*" if P[i, j] < 0.05 else "")
        col = "white" if abs(M[i, j]) > 0.55 else INK
        ax.text(j, i - 0.08, f"{M[i, j]:.2f}", ha="center", va="center", fontsize=13, color=col, fontweight="bold")
        ax.text(j, i + 0.25, star, ha="center", va="center", fontsize=11, color=col)
ax.set_xlim(-.5, n - 1.5); ax.set_ylim(n - .5, .5)
ax.set_xticks(range(n - 1)); ax.set_xticklabels(T[:-1], rotation=40, ha="right")
ax.set_yticks(range(1, n)); ax.set_yticklabels(T[1:])
for s in ax.spines.values(): s.set_visible(False)
ax.tick_params(length=0)
cb = fig.colorbar(plt.cm.ScalarMappable(cmap=cmap, norm=nm), ax=ax, shrink=0.75, pad=0.02)
cb.set_label("Genetic correlation, rg"); cb.outline.set_visible(False)
nsig = int((P[np.tril_indices(n, -1)] < bonf).sum())
fig.text(0.02, 0.01, f"LDSC --rg, 1,066,399 harmonised SNPs. *** p < 0.05/{len(R)} (Bonferroni), * p < 0.05; "
         f"{nsig} of {len(R)} pairs Bonferroni-significant.\nDashed outline: pair not in the thesis. Colour capped at |rg| = 1.",
         fontsize=8.5, color="#4A5563")
fig.tight_layout(rect=(0, 0.05, 1, 1))
fig.savefig("fig/Figure_rg_heatmap_all15.png", dpi=300); fig.savefig("fig/Figure_rg_heatmap_all15.pdf")
print("wrote fig/Figure_rg_heatmap_all15.png/.pdf and results/rg_all15.tsv")
