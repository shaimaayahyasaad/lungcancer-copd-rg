#!/usr/bin/env python
"""02e_preprocessing_qc.py - what the LDSC munging filters removed, shown on the raw GWAS files.

Re-applies munge_sumstats.py's filters to each raw file, in munge's own order:
  1 missing values  2 MAF <= 1%  3 P outside (0,1]  4 not a SNP / strand-ambiguous
  5 duplicated rsID (first kept)  6 low N (N < 90th percentile / 1.5; GSCAN only)
and labels every variant with the first filter it fails. Counts should equal the munge logs
(results/munge_qc_summary.txt): the script prints both side by side.

Usage (from ~/thesis_rerun, env gwaslab_rerun or ldsc_rerun):
  python scripts/02e_preprocessing_qc.py                 # all six GWAS
  python scripts/02e_preprocessing_qc.py J10_COPD GSCAN_SmkInit
Writes
  fig/Figure_preprocessing_<trait>.png/.pdf             one figure per GWAS
  fig/Figure_preprocessing_COPD_SmkInit.png/.pdf        the two-GWAS summary (if both were run)
  results/preprocessing_qc_<trait>.tsv                  counts per filter, per allele class
"""
import os, sys, itertools
import numpy as np, pandas as pd
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt

FINNGEN = {"C3_BRONCHUS_LUNG_WIDE": "Lung cancer", "C3_LUNG_NONSMALL_WIDE": "NSCLC",
           "J10_COPD": "COPD", "SMOKING_DEPEND": "Smoking dependency"}
GSCAN = {"GSCAN_SmkInit": "Smoking initiation", "GSCAN_CigDay": "Cigarettes per day"}
LABEL = {**FINNGEN, **GSCAN}
STEPS = ["Kept", "Missing value", "MAF ≤ 1%", "P out of range", "Not a SNP", "Strand-ambiguous",
         "Duplicated rsID", "Low N"]
COL = {"Kept": "#2A9D8F", "Missing value": "#7A8794", "MAF ≤ 1%": "#1F6FA8", "P out of range": "#16324F",
       "Not a SNP": "#B9C3CC", "Strand-ambiguous": "#C8601C", "Duplicated rsID": "#8E5BA8", "Low N": "#E2A33B"}
INK, INK2, RULE = "#16324F", "#4A5563", "#E1E5EA"
plt.rcParams.update({"font.family": ["DejaVu Sans"], "font.size": 10, "axes.edgecolor": INK, "axes.linewidth": 0.8,
                     "xtick.color": INK, "ytick.color": INK, "axes.labelcolor": INK})
COMP = {"A": "T", "T": "A", "C": "G", "G": "C"}
VALID = {a + b for a, b in itertools.product("ACGT", "ACGT") if a != b and COMP[a] != b}
AMBIG = {"AT", "TA", "CG", "GC"}
os.makedirs("fig", exist_ok=True); os.makedirs("results", exist_ok=True)


def load(t):
    if t in FINNGEN:
        nc = pd.read_csv("results/finngen_R13_endpoints.tsv", sep="\t", index_col=0)
        d = pd.read_csv(f"data/finngen/finngen_R13_{t}.gz", sep="\t",
                        usecols=["rsids", "alt", "ref", "pval", "beta", "af_alt"], dtype={"rsids": str}, na_values=["."])
        d = d.rename(columns={"rsids": "SNP", "alt": "A1", "ref": "A2", "pval": "P", "beta": "BETA", "af_alt": "FRQ"})
        d["N"] = float(nc.loc[t].iloc[0] + nc.loc[t].iloc[1])
        return d
    d = pd.read_csv(f"data/gscan/GSCAN_{t.split('_')[1]}_2022_GWAS_SUMMARY_STATS_EUR.txt.gz", sep="\t",
                    usecols=["RSID", "EFFECT_ALLELE", "OTHER_ALLELE", "P", "BETA", "AF_1000G", "N"], dtype={"RSID": str}, na_values=["."])
    return d.rename(columns={"RSID": "SNP", "EFFECT_ALLELE": "A1", "OTHER_ALLELE": "A2", "AF_1000G": "FRQ"})


def classify(d):
    fate = np.full(len(d), "Kept", dtype=object)
    na = d[["SNP", "A1", "A2", "P", "BETA", "FRQ", "N"]].isna().any(axis=1).values
    fate[na] = "Missing value"
    live = ~na
    maf = np.minimum(d.FRQ.values, 1 - d.FRQ.values)
    bad = live & ~((maf > 0.01) & (d.FRQ.values >= 0) & (d.FRQ.values <= 1)); fate[bad] = "MAF ≤ 1%"; live &= ~bad
    bad = live & ~((d.P.values > 0) & (d.P.values <= 1)); fate[bad] = "P out of range"; live &= ~bad
    pair = (d.A1.astype(str).str.upper() + d.A2.astype(str).str.upper()).values
    ok = pd.Series(pair).isin(VALID).values
    amb = pd.Series(pair).isin(AMBIG).values
    fate[live & ~ok & amb] = "Strand-ambiguous"; fate[live & ~ok & ~amb] = "Not a SNP"; live &= ok
    idx = np.where(live)[0]
    dup = pd.Series(d.SNP.values[idx]).duplicated().values
    fate[idx[dup]] = "Duplicated rsID"; live[idx[dup]] = False
    nmin = np.quantile(d.N.values[live], 0.9) / 1.5
    bad = live & (d.N.values < nmin); fate[bad] = "Low N"
    return fate, maf, pair, nmin


def qq_points(p, n_keep=200_000, rng=np.random.default_rng(1)):
    p = np.sort(p[np.isfinite(p) & (p > 0) & (p <= 1)]); n = len(p)
    exp = -np.log10((np.arange(1, n + 1) - 0.5) / n); obs = -np.log10(p)
    keep = (obs > 3) | (rng.random(n) < n_keep / n)
    return exp[keep], obs[keep]


def lambda_gc(p):
    from scipy.stats import chi2
    p = p[np.isfinite(p) & (p > 0) & (p <= 1)]
    return chi2.isf(np.median(p), 1) / chi2.ppf(0.5, 1)


def draw(axs, t, d, fate, maf, pair, nmin, panel_titles=True):
    lab = LABEL[t]
    ax = axs[0]   # ---- funnel of removals
    cnt = pd.Series(fate).value_counts().reindex(STEPS, fill_value=0)
    rem = cnt.drop("Kept"); rem = rem[rem > 0]
    yy = np.arange(len(rem))[::-1]
    ax.barh(yy, rem.values / 1e6, color=[COL[s] for s in rem.index], height=0.6)
    for yi, (s, v) in zip(yy, rem.items()):
        ax.text(v / 1e6 + rem.max() / 1e6 * 0.02, yi, f"{v:,}", va="center", fontsize=9, color=INK2)
    ax.set_yticks(yy); ax.set_yticklabels(rem.index)
    ax.set_xlim(0, rem.max() / 1e6 * 1.45); ax.set_xlabel("Variants removed (millions)")
    ax.set_title(f"{lab}\n{len(d):,} read → {cnt['Kept']:,} kept", loc="left", fontsize=10.5, color=INK)

    ax = axs[1]   # ---- MAF histogram by fate
    bins = np.linspace(0, 0.5, 51)
    m = np.nan_to_num(maf, nan=-1)
    bottom = np.zeros(len(bins) - 1)
    for s in ["Kept", "MAF ≤ 1%", "Strand-ambiguous", "Not a SNP", "Duplicated rsID", "Low N", "P out of range"]:
        h, _ = np.histogram(m[fate == s], bins=bins)
        if h.sum() == 0: continue
        ax.bar(bins[:-1], h, width=np.diff(bins), bottom=bottom, align="edge", color=COL[s], lw=0, label=s)
        bottom += h
    ax.set_yscale("log"); ax.set_ylim(bottom=1e3)
    ax.axvline(0.01, color=INK, lw=0.9, ls=(0, (3, 2)))
    ax.text(0.015, 0.97, "MAF = 1%", transform=ax.get_xaxis_transform(), fontsize=8.5, color=INK, va="top")
    ax.set_xlabel("Minor allele frequency"); ax.set_ylabel("Variants (log)")
    ax.set_title("Allele frequency\nof every variant", loc="left", fontsize=10.5, color=INK)

    ax = axs[2]   # ---- allele class
    alive = fate != "Missing value"
    cls = np.where(pd.Series(pair).isin(AMBIG).values, "A/T or C/G\n(ambiguous)",
                   np.where(pd.Series(pair).isin(VALID).values, "Other SNP\n(unambiguous)", "Indel /\nmulti-base"))
    order = ["Other SNP\n(unambiguous)", "A/T or C/G\n(ambiguous)", "Indel /\nmulti-base"]
    tab = pd.crosstab(cls[alive], fate[alive]).reindex(order, fill_value=0)
    left = np.zeros(len(order))
    for s in ["Kept", "MAF ≤ 1%", "Strand-ambiguous", "Not a SNP", "Duplicated rsID", "Low N", "P out of range"]:
        if s not in tab.columns: continue
        v = tab[s].values / 1e6
        ax.barh(np.arange(len(order))[::-1], v, left=left, color=COL[s], height=0.6, lw=0)
        left += v
    ax.set_yticks(np.arange(len(order))[::-1]); ax.set_yticklabels(order)
    ax.set_xlabel("Variants (millions), coloured by fate")
    ax.set_title("Allele type\n ", loc="left", fontsize=10.5, color=INK)

    ax = axs[3]   # ---- N per SNP, or QQ
    if t in GSCAN:
        n = d.N.values[np.isfinite(d.N.values)]
        ax.hist(n / 1e3, bins=80, color="#9DB4C8", lw=0)
        ax.axvline(nmin / 1e3, color=COL["Low N"], lw=1.6)
        ax.text(nmin / 1e3, 0.97, f"  N < {nmin:,.0f}\n  removed", transform=ax.get_xaxis_transform(),
                fontsize=8.5, color=COL["Low N"], va="top")
        ax.set_yscale("log"); ax.set_xlabel("Sample size per SNP (thousands)"); ax.set_ylabel("Variants (log)")
        ax.set_title("Sample size per SNP\n ", loc="left", fontsize=10.5, color=INK)
    else:
        for s, c, nm in [(None, "#9DB4C8", "All read"), ("Kept", COL["Kept"], "Kept")]:
            p = d.P.values if s is None else d.P.values[fate == s]
            e, o = qq_points(p)
            ax.scatter(e, np.minimum(o, 30), s=3, color=c, lw=0, label=f"{nm} (λGC {lambda_gc(p):.3f})", rasterized=True)
        mx = max(ax.get_xlim()[1], 1); ax.plot([0, mx], [0, mx], color=INK, lw=0.7, ls=(0, (3, 2)))
        ax.set_xlabel("Expected −log10 P"); ax.set_ylabel("Observed −log10 P (capped at 30)")
        ax.legend(frameon=False, fontsize=8.5, loc="upper left", markerscale=3)
        ax.set_title(f"QQ before vs after QC\nN = {d.N.iloc[0]:,.0f} for every SNP", loc="left", fontsize=10.5, color=INK)
    for a in axs:
        for s in ("top", "right"): a.spines[s].set_visible(False)


def legend(fig, y):
    h = [plt.Rectangle((0, 0), 1, 1, color=COL[s]) for s in STEPS]
    fig.legend(h, STEPS, loc="lower center", bbox_to_anchor=(0.5, y), ncol=8, frameon=False, fontsize=9)


traits = sys.argv[1:] or list(LABEL)
munge_log = {}
store = {}
for t in traits:
    print(f"== {t}: reading raw file", flush=True)
    d = load(t)
    fate, maf, pair, nmin = classify(d)
    cnt = pd.Series(fate).value_counts().reindex(STEPS, fill_value=0)
    out = cnt.rename("variants").to_frame(); out.loc["Read"] = len(d)
    out.loc["N threshold"] = round(nmin)
    out.to_csv(f"results/preprocessing_qc_{t}.tsv", sep="\t")
    print(out.to_string())
    logf = f"munged/{t}.log"
    if os.path.exists(logf):
        print("-- munge log for comparison:")
        for line in open(logf):
            if line.startswith(("Read", "Removed", "Writing")): print("   " + line.rstrip())
    fig, axs = plt.subplots(1, 4, figsize=(19, 4.4), gridspec_kw=dict(wspace=0.42))
    draw(axs, t, d, fate, maf, pair, nmin)
    legend(fig, -0.1)
    fig.savefig(f"fig/Figure_preprocessing_{t}.png", dpi=250, bbox_inches="tight")
    fig.savefig(f"fig/Figure_preprocessing_{t}.pdf", bbox_inches="tight"); plt.close(fig)
    if t in ("J10_COPD", "GSCAN_SmkInit"):
        store[t] = (d, fate, maf, pair, nmin)
    else:
        del d

if len(store) == 2:
    fig, axs = plt.subplots(2, 4, figsize=(19, 9), gridspec_kw=dict(wspace=0.42, hspace=0.5))
    for r, t in enumerate(["J10_COPD", "GSCAN_SmkInit"]):
        draw(axs[r], t, *store[t])
    for a, l in zip(axs.flat, "abcdefgh"):
        a.text(-0.16, 1.08, l, transform=a.transAxes, fontsize=14, fontweight="bold")
    legend(fig, 0.0)
    fig.savefig("fig/Figure_preprocessing_COPD_SmkInit.png", dpi=250, bbox_inches="tight")
    fig.savefig("fig/Figure_preprocessing_COPD_SmkInit.pdf", bbox_inches="tight")
print("done")
