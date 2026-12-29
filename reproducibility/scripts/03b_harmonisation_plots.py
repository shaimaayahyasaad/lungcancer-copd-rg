#!/usr/bin/env python
"""03b_harmonisation_plots.py - visual check of the harmonised SNP set (after step 03).

Reads munged/<trait>.sumstats.gz and munged/<trait>.harm.sumstats.gz (columns SNP A1 A2 Z N).
Writes
  fig/Figure_harmonisation_results.png/.pdf
    a  SNPs per trait: after munging -> in LD reference -> harmonised (1,066,399)
    b  allele orientation relative to COPD: same A1 vs swapped (LDSC flips the sign of Z)
    c  Z lung cancer vs Z COPD (aligned to the COPD effect allele)
    d  Z smoking initiation vs Z COPD
  results/harmonisation_orientation.tsv
Run from ~/thesis_rerun:  python scripts/03b_harmonisation_plots.py   (env: gwaslab_rerun or ldsc_rerun)
"""
import os
import numpy as np, pandas as pd
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt

TRAITS = [("C3_BRONCHUS_LUNG_WIDE", "Lung cancer"), ("C3_LUNG_NONSMALL_WIDE", "NSCLC"),
          ("J10_COPD", "COPD"), ("SMOKING_DEPEND", "Smoking dependency"),
          ("GSCAN_SmkInit", "Smoking initiation"), ("GSCAN_CigDay", "Cigarettes per day")]
REF, X_TRAIT = "J10_COPD", "C3_BRONCHUS_LUNG_WIDE"
BLUE, TEAL, ORANGE, GREY, INK, INK2, RULE = "#1F6FA8", "#2A9D8F", "#C8601C", "#B8BEC6", "#16324F", "#4A5563", "#E1E5EA"
plt.rcParams.update({"font.family": ["DejaVu Sans"], "font.size": 10, "axes.edgecolor": INK, "axes.linewidth": 0.8,
                     "xtick.color": INK, "ytick.color": INK, "axes.labelcolor": INK})
os.makedirs("fig", exist_ok=True)

ref_snps = set(pd.read_csv("ref/UKBB.EUR.rsid.l2.ldscore.gz", sep=r"\s+", usecols=["SNP"]).SNP)
counts, harm = [], {}
for t, lab in TRAITS:
    m = pd.read_csv(f"munged/{t}.sumstats.gz", sep="\t", usecols=["SNP", "A1", "A2", "Z"], dtype={"SNP": str})
    n_munged, n_ref = len(m), int(m.SNP.isin(ref_snps).sum())
    h = pd.read_csv(f"munged/{t}.harm.sumstats.gz", sep="\t", usecols=["SNP", "A1", "A2", "Z"],
                    dtype={"SNP": str}).set_index("SNP")
    harm[t] = h
    counts.append((lab, n_munged, n_ref, len(h)))
    print(f"{lab}: munged {n_munged:,} | in LD reference {n_ref:,} | harmonised {len(h):,}")

r = harm[REF]
orient = []
for t, lab in TRAITS:
    h = harm[t].reindex(r.index)
    same = int((h.A1 == r.A1).sum()); swap = int((h.A1 == r.A2).sum())
    orient.append((lab, same, swap, len(h) - same - swap))
orient = pd.DataFrame(orient, columns=["trait", "same_A1_as_COPD", "swapped", "other"])
orient.to_csv("results/harmonisation_orientation.tsv", sep="\t", index=False)
print(orient.to_string(index=False))

def aligned_z(t):
    x = harm[t].reindex(r.index)
    return x.Z.values * np.where(x.A1.values == r.A1.values, 1.0, -1.0)
PAIRS = [("C3_BRONCHUS_LUNG_WIDE", "Lung cancer"), ("GSCAN_SmkInit", "Smoking initiation")]
z_ref = r.Z.values
zz = {t: aligned_z(t) for t, _ in PAIRS}
rr = {t: np.corrcoef(zz[t][np.isfinite(zz[t]) & np.isfinite(z_ref)], z_ref[np.isfinite(zz[t]) & np.isfinite(z_ref)])[0, 1] for t, _ in PAIRS}
for t, lab in PAIRS:
    print(f"Pearson r of Z ({lab} vs COPD), aligned to the COPD effect allele: {rr[t]:.3f}")

fig = plt.figure(figsize=(13, 9.2))
gs = fig.add_gridspec(2, 2, hspace=0.42, wspace=0.32)

# a ---- SNP counts per trait
ax = fig.add_subplot(gs[0, 0])
labs = [c[0] for c in counts]; y = np.arange(len(labs))[::-1]
for yi, (lab, a, b, c) in zip(y, counts):
    ax.plot([c, a], [yi, yi], color=RULE, lw=3, solid_capstyle="round", zorder=1)
    ax.scatter([a], [yi], s=70, color=GREY, zorder=3, label="After munging" if yi == y[0] else None)
    ax.scatter([b], [yi], s=70, color=BLUE, zorder=3, label="In LD reference" if yi == y[0] else None)
    ax.scatter([c], [yi], s=70, color=TEAL, marker="D", zorder=4, label="Harmonised" if yi == y[0] else None)
    ax.text(a * 1.12, yi, f"{a/1e6:.2f} M", va="center", fontsize=9, color=INK2)
ax.set_xscale("log"); ax.set_xlim(min(c[3] for c in counts) * 0.7, max(c[1] for c in counts) * 1.9)
ticks = [t for t in (1e6, 2e6, 5e6, 1e7, 2e7) if ax.get_xlim()[0] < t < ax.get_xlim()[1]]
ax.set_xticks(ticks); ax.set_xticklabels([f"{t/1e6:.0f} M" for t in ticks])
ax.set_yticks(y); ax.set_yticklabels(labs)
ax.set_xlabel("SNPs (log scale)")
ax.set_title(f"All six traits end on the same {counts[0][3]:,} SNPs", fontsize=11, loc="left", color=INK)
ax.legend(frameon=False, loc="lower right", fontsize=9)
ax.xaxis.grid(True, color=RULE, lw=0.6); ax.set_axisbelow(True)

# b ---- allele orientation relative to COPD
ax = fig.add_subplot(gs[0, 1])
o = orient[orient.trait != "COPD"].iloc[::-1]
tot = o.same_A1_as_COPD + o.swapped + o.other
yb = np.arange(len(o))
ax.barh(yb, o.same_A1_as_COPD / tot * 100, color=BLUE, height=0.55, label="Same effect allele as COPD")
ax.barh(yb, o.swapped / tot * 100, left=o.same_A1_as_COPD / tot * 100, color=ORANGE, height=0.55,
        label="Opposite effect allele (sign of Z flipped)")
for yi, (s, w, t) in zip(yb, zip(o.same_A1_as_COPD, o.swapped, tot)):
    ax.text(101, yi, f"{w/t:.1%} opposite", va="center", fontsize=9, color=INK2)
ax.set_yticks(yb); ax.set_yticklabels(o.trait); ax.set_xlim(0, 100); ax.set_xlabel("% of harmonised SNPs")
ax.set_title("Effect-allele orientation vs COPD", fontsize=11, loc="left", color=INK)
ax.legend(frameon=False, loc="upper center", bbox_to_anchor=(0.5, -0.17), ncol=2, fontsize=9)
for s in ("top", "right"): ax.spines[s].set_visible(False)

# c, d ---- Z vs Z for two pairs
lim = 8
for k, (t, lab) in enumerate(PAIRS):
    ax = fig.add_subplot(gs[1, k])
    z2 = zz[t]; ok = np.isfinite(z2) & np.isfinite(z_ref)
    hb = ax.hexbin(np.clip(z_ref[ok], -lim, lim), np.clip(z2[ok], -lim, lim), gridsize=70, bins="log",
                   cmap="Blues", mincnt=1, extent=(-lim, lim, -lim, lim), linewidths=0)
    ax.axhline(0, color=INK2, lw=0.5); ax.axvline(0, color=INK2, lw=0.5)
    ax.set_xlim(-lim, lim); ax.set_ylim(-lim, lim); ax.set_aspect("equal")
    ax.set_xlabel("Z, COPD"); ax.set_ylabel(f"Z, {lab.lower()}")
    ax.set_title(f"{lab} vs COPD, same effect allele", fontsize=11, loc="left", color=INK)
    ax.text(0.03, 0.96, f"r = {rr[t]:.3f}\n{ok.sum():,} SNPs", transform=ax.transAxes, va="top", fontsize=10, color=INK,
            bbox=dict(boxstyle="round,pad=0.3", fc="white", ec=RULE))
    fig.colorbar(hb, ax=ax, shrink=0.8, label="SNPs per hexagon (log)")

for i, a in enumerate([fig.axes[0], fig.axes[1], fig.axes[2], fig.axes[4]]):
    a.text(-0.12 if i in (0, 2) else -0.22, 1.06, "abcd"[i], transform=a.transAxes, fontsize=15, fontweight="bold")
fig.text(0.5, 0.005, f"Z clipped at ±{lim} for display; r is the Pearson correlation of Z over all harmonised SNPs, "
         "not the LDSC genetic correlation.", ha="center", fontsize=8.5, color=INK2)
fig.savefig("fig/Figure_harmonisation_results.png", dpi=300, bbox_inches="tight")
fig.savefig("fig/Figure_harmonisation_results.pdf", bbox_inches="tight")
print("wrote fig/Figure_harmonisation_results.png/.pdf and results/harmonisation_orientation.tsv")
