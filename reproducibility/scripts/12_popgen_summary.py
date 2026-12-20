#!/usr/bin/env python
"""12_popgen_summary.py - PCA variance, ADMIXTURE CV errors and mean ancestry per population;
figures for the defence (Methods 2.9). ADMIXTURE .Q rows follow pruned.fam."""
import re
import pandas as pd
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt

ORDER = ["GWD", "MSL", "ESN", "YRI", "LWK", "CEU", "GBR", "TSI"]
panel = pd.read_csv("data/1kg/panel.tsv", sep="\t")[["sample", "pop"]]
ev = pd.read_csv("results/popgen/pca.eigenvec", sep=r"\s+").rename(columns={"#FID": "FID", "#IID": "IID"})
ev = ev.merge(panel, left_on="IID", right_on="sample", how="left")
val = pd.read_csv("results/popgen/pca.eigenval", header=None)[0]
pct = 100 * val / val.sum()
pd.DataFrame({"PC": [f"PC{i+1}" for i in range(len(val))], "eigenvalue": val, "pct_of_top10": pct}).to_csv(
    "results/popgen/pca_variance.tsv", sep="\t", index=False)
print("% of top-10 PC variance, PC1-PC3:", [round(x, 1) for x in pct[:3]])

cv = [l for l in open("results/popgen/admixture/cv_errors.txt") if "CV error" in l]
cvt = pd.DataFrame([(int(re.search(r"K=(\d+)", l).group(1)), float(l.split(":")[-1])) for l in cv],
                   columns=["K", "cv_error"]).sort_values("K")
cvt.to_csv("results/popgen/admixture_cv_errors.tsv", sep="\t", index=False)
print(cvt.to_string(index=False)); print("Lowest CV error at K =", int(cvt.loc[cvt.cv_error.idxmin(), "K"]))

fam = pd.read_csv("results/popgen/pruned.fam", sep=r"\s+", header=None)[1]
pops = fam.map(dict(zip(panel["sample"], panel["pop"])))
means = {}
for K in range(2, 7):
    Q = pd.read_csv(f"results/popgen/admixture/pruned.{K}.Q", sep=r"\s+", header=None)
    Q.columns = [f"C{i+1}" for i in range(K)]; Q["pop"] = pops.values
    means[K] = Q.groupby("pop").mean().reindex(ORDER).round(3)
    means[K].to_csv(f"results/popgen/admixture_K{K}_means.tsv", sep="\t")
print("\nMean ancestry proportions, K = 4:\n", means[4].to_string())

fig, ax = plt.subplots(1, 2, figsize=(11, 4.5))
for p in ORDER:
    s = ev[ev["pop"] == p]
    ax[0].scatter(s.PC1, s.PC2, s=6, label=p); ax[1].scatter(s.PC2, s.PC3, s=6, label=p)
ax[0].set_xlabel(f"PC1 ({pct[0]:.1f}%)"); ax[0].set_ylabel(f"PC2 ({pct[1]:.1f}%)")
ax[1].set_xlabel(f"PC2 ({pct[1]:.1f}%)"); ax[1].set_ylabel(f"PC3 ({pct[2]:.1f}%)")
ax[1].legend(frameon=False, fontsize=8, markerscale=2, loc="best")
fig.tight_layout(); fig.savefig("fig/pca.png", dpi=200)
print("Saved fig/pca.png")
