#!/usr/bin/env python
"""Publication-quality figures for the lung cancer-COPD shared-genetics project.

Reads every number from the committed result files (no values are typed in):
  results/h2_<ENDPOINT>.log          LDSC heritability
  results/rg_*.log                   LDSC genetic correlations
  results/gsem_*.tsv                 Genomic SEM models
  results/partb_risk_allele_freq.tsv 1000 Genomes risk-allele frequencies
  data/panukb/phenotype_manifest.tsv.bgz  Pan-UKB case counts and QC
  munged/<ENDPOINT>.log              LDSC munge QC

Writes fig/paper/Figure1..3 and FigureS1..S2 as vector PDF and 600-dpi PNG.
Style: Nature-like (sans serif 6-7 pt, 0.5 pt lines, panel letters, 183 mm width).
Run from the project root:  python scripts/09_paper_figures.py
"""
import glob, os, re, warnings, logging
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import FuncFormatter

logging.getLogger("matplotlib.font_manager").setLevel(logging.ERROR)
warnings.filterwarnings("ignore")
OUT = "fig/paper"
os.makedirs(OUT, exist_ok=True)
MM = 1 / 25.4
FULL, HALF = 183 * MM, 89 * MM

# Colour-blind-checked categorical palette (validated: CVD dE >= 9, normal-vision dE >= 24)
BLUE, ORANGE, GREEN = "#2a78d6", "#eb6834", "#1baf7a"
GREY, INK, INK2, RULE = "#8a8984", "#111111", "#4d4d4d", "#d9d9d9"

plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["Arial", "Helvetica", "Liberation Sans", "DejaVu Sans"],
    "font.size": 7, "axes.titlesize": 7, "axes.labelsize": 7,
    "xtick.labelsize": 6.5, "ytick.labelsize": 6.5, "legend.fontsize": 6.5,
    "axes.linewidth": 0.5, "xtick.major.width": 0.5, "ytick.major.width": 0.5,
    "xtick.major.size": 2.5, "ytick.major.size": 2.5, "lines.linewidth": 0.8,
    "axes.edgecolor": INK, "axes.labelcolor": INK, "xtick.color": INK, "ytick.color": INK,
    "axes.spines.top": False, "axes.spines.right": False,
    "pdf.fonttype": 42, "ps.fonttype": 42, "svg.fonttype": "none",
    "savefig.dpi": 600, "figure.dpi": 150,
})

ENDPOINTS = [("C3_BRONCHUS_LUNG_WIDE", "Lung cancer"), ("C3_LUNG_NONSMALL_WIDE", "NSCLC"),
             ("J10_COPD", "COPD"), ("SMOKING_DEPEND", "Smoking dependency")]
NAMES = {"C3_BRONCHUS_LUNG_WIDE": "Lung cancer", "C3_LUNG_NONSMALL_WIDE": "NSCLC",
         "J10_COPD": "COPD", "SMOKING_DEPEND": "Smoking dependency (FinnGen)",
         "GSCAN_SmkInit": "Smoking initiation (GSCAN)", "GSCAN_CigDay": "Cigarettes per day (GSCAN)"}


def panel(ax, letter, dx=-0.02):
    ax.text(dx, 1.02, letter, transform=ax.transAxes, fontsize=8, fontweight="bold",
            va="bottom", ha="right")


def save(fig, name):
    fig.savefig(f"{OUT}/{name}.pdf", bbox_inches="tight")
    fig.savefig(f"{OUT}/{name}.png", bbox_inches="tight")
    plt.close(fig)
    print("wrote", f"{OUT}/{name}.pdf/.png")


def xgrid(ax):
    ax.xaxis.grid(True, color=RULE, lw=0.4)
    ax.set_axisbelow(True)


# ---------------------------------------------------------------- readers
def read_h2(code):
    txt = open(f"results/h2_{code}.log").read()
    h2, se = map(float, re.search(r"Total Observed scale h2: ([\d.eE-]+) \(([\d.eE-]+)\)", txt).groups())
    ic, ics = map(float, re.search(r"Intercept: ([\d.eE-]+) \(([\d.eE-]+)\)", txt).groups())
    return h2, se, ic, ics


def read_rg():
    rows = []
    for f in sorted(glob.glob("results/rg_*.log")):
        lines = open(f).read().splitlines()
        try:
            i = next(k for k, l in enumerate(lines) if l.startswith("Summary of Genetic Correlation Results"))
        except StopIteration:
            continue
        hdr = lines[i + 1].split()
        for l in lines[i + 2:]:
            if not l.strip():
                break
            rows.append(dict(zip(hdr, l.split())))
    df = pd.DataFrame(rows)
    for c in ["rg", "se", "p", "gcov_int", "gcov_int_se"]:
        df[c] = pd.to_numeric(df[c], errors="coerce")
    key = lambda s: os.path.basename(s).replace(".harm.sumstats.gz", "").replace(".sumstats.gz", "")
    df["t1"], df["t2"] = df.p1.map(key), df.p2.map(key)
    df = df[df.p1.str.contains("harm") & df.p2.str.contains("harm")]
    return df.drop_duplicates(["t1", "t2"], keep="last")


def read_gsem():
    out = {}
    for m in ["smoking_initiation", "cigs_per_day", "both"]:
        d = pd.read_csv(f"results/gsem_{m}.tsv", sep="\t")
        g = lambda l, o, r: d[(d.lhs == l) & (d.op == o) & (d.rhs == r)].iloc[0]
        res = g("LC", "~~", "COPD")
        preds = d[(d.lhs == "LC") & (d.op == "~")].rhs.tolist()
        b1 = {p: g("LC", "~", p).STD_Genotype for p in preds}
        b2 = {p: g("COPD", "~", p).STD_Genotype for p in preds}
        via = sum(b1[p] * b2[p] for p in preds)
        if len(preds) == 2:
            r12 = g(preds[0], "~~", preds[1]).STD_Genotype
            via += (b1[preds[0]] * b2[preds[1]] + b1[preds[1]] * b2[preds[0]]) * r12
        out[m] = dict(resid=res.STD_Genotype, resid_se=res.STD_Genotype_SE, p=res.p_value,
                      resid_rg=res.STD_All, via=via, total=via + res.STD_Genotype)
    return out


def read_panukb():
    pu = pd.read_csv("data/panukb/phenotype_manifest.tsv.bgz", sep="\t", compression="gzip", low_memory=False)
    pu["phenocode"] = pu.phenocode.astype(str)
    defs = [("phecode", "165.1", "Lung cancer (phecode 165.1)"), ("icd10", "C34", "Lung cancer (ICD-10 C34)"),
            ("phecode", "496", "COPD (phecode 496)"), ("phecode", "496.2", "Chronic bronchitis (496.2)"),
            ("phecode", "496.21", "Obstructive chronic bronchitis (496.21)"), ("icd10", "J44", "COPD (ICD-10 J44)")]
    rows = []
    for tt, pc, lab in defs:
        r = pu[(pu.trait_type == tt) & (pu.phenocode == pc)].iloc[0]
        qc = str(r.get("pops_pass_qc")) if pd.notna(r.get("pops_pass_qc")) else ""
        rows.append(dict(label=lab, afr=r.get("n_cases_AFR"), eur=r.get("n_cases_EUR"),
                         afr_pass="AFR" in qc.split(","), eur_pass="EUR" in qc.split(",")))
    return pd.DataFrame(rows)


def read_munge(code):
    txt = open(f"munged/{code}.log").read()
    num = lambda pat: int(re.search(pat, txt).group(1))
    return dict(read=num(r"Read (\d+) SNPs"), missing=num(r"Removed (\d+) SNPs with missing"),
                maf=num(r"Removed (\d+) SNPs with MAF"), amb=num(r"Removed (\d+) variants that were not SNPs"),
                dup=num(r"Removed (\d+) SNPs with duplicated"), kept=num(r"Writing summary statistics for (\d+) SNPs"))


# ---------------------------------------------------------------- Figure 1: h2 + rg
def figure1():
    h2 = pd.DataFrame([(lab, *read_h2(c)) for c, lab in ENDPOINTS], columns=["lab", "h2", "se", "ic", "ics"])
    rg = read_rg()
    order = [("C3_BRONCHUS_LUNG_WIDE", "J10_COPD"), ("C3_LUNG_NONSMALL_WIDE", "J10_COPD"),
             ("C3_BRONCHUS_LUNG_WIDE", "GSCAN_SmkInit"), ("C3_BRONCHUS_LUNG_WIDE", "GSCAN_CigDay"),
             ("J10_COPD", "GSCAN_SmkInit"), ("J10_COPD", "GSCAN_CigDay"),
             ("C3_BRONCHUS_LUNG_WIDE", "SMOKING_DEPEND"), ("J10_COPD", "SMOKING_DEPEND")]
    groups = [BLUE, BLUE, ORANGE, ORANGE, ORANGE, ORANGE, GREY, GREY]

    fig = plt.figure(figsize=(FULL, 62 * MM))
    gs = fig.add_gridspec(1, 2, width_ratios=[0.8, 1.25], wspace=0.75)

    ax = fig.add_subplot(gs[0])
    y = np.arange(len(h2))[::-1]
    ax.errorbar(h2.h2, y, xerr=1.96 * h2.se, fmt="o", ms=3.5, color=BLUE, ecolor=BLUE, elinewidth=0.8, capsize=0)
    for yi, r in zip(y, h2.itertuples()):
        ax.text(r.h2 + 1.96 * r.se + 0.0015, yi, f"{r.h2:.3f}", va="center", fontsize=6, color=INK2)
    ax.set_yticks(y); ax.set_yticklabels(h2.lab)
    ax.set_xlim(0, max(h2.h2 + 1.96 * h2.se) * 1.35)
    ax.set_xlabel("SNP heritability (observed scale)")
    ax.tick_params(axis="y", length=0); ax.spines["left"].set_visible(False); xgrid(ax)
    panel(ax, "a", dx=-0.5)

    ax = fig.add_subplot(gs[1])
    ys, y0 = [], 0.0
    for i in range(len(order)):
        if i in (2, 6):
            y0 += 0.7
        ys.append(-(i + y0))
    ax.axvline(0, color=INK, lw=0.5)
    for yi, (a, b), col in zip(ys, order, groups):
        r = rg[(rg.t1 == a) & (rg.t2 == b)]
        if r.empty:
            continue
        r = r.iloc[0]
        lo, hi = r.rg - 1.96 * r.se, min(r.rg + 1.96 * r.se, 1)
        ax.plot([lo, hi], [yi, yi], color=col, lw=1.1, solid_capstyle="round")
        ax.plot(r.rg, yi, "o", ms=3.5, color=col, mec="white", mew=0.4)
        ax.text(1.04, yi, f"{r.rg:.2f} ({lo:.2f}–{hi:.2f})", va="center", fontsize=6, color=INK2,
                transform=ax.get_yaxis_transform())
    labels = [f"{NAMES[a]} – {NAMES[b]}".replace(" (FinnGen)", "").replace(" (GSCAN)", "") for a, b in order]
    ax.set_yticks(ys); ax.set_yticklabels(labels)
    for yy, t in [(ys[0] + 0.75, "FinnGen disease pairs"), (ys[2] + 0.75, "GSCAN 2022 smoking"),
                  (ys[6] + 0.75, "FinnGen smoking dependency")]:
        ax.text(0.01, yy, t, fontsize=6, color=INK2, fontstyle="italic", va="center",
                transform=ax.get_yaxis_transform())
    ax.set_xlim(0, 1); ax.set_ylim(ys[-1] - 0.7, ys[0] + 1.2)
    ax.set_xlabel("Genetic correlation, $r_g$ (95% CI)")
    ax.tick_params(axis="y", length=0); ax.spines["left"].set_visible(False); xgrid(ax)
    ax.text(1.04, 1.0, "$r_g$ (95% CI)", transform=ax.transAxes, fontsize=6, color=INK, va="bottom")
    panel(ax, "b", dx=-0.62)
    save(fig, "Figure1_heritability_genetic_correlation")


# ---------------------------------------------------------------- Figure 2: Genomic SEM
def figure2():
    g = read_gsem()
    models = [("smoking_initiation", "Smoking initiation"), ("cigs_per_day", "Cigarettes per day"),
              ("both", "Both smoking measures")]
    fig = plt.figure(figsize=(FULL, 48 * MM))
    gs = fig.add_gridspec(1, 2, width_ratios=[1.35, 1], wspace=0.55)

    ax = fig.add_subplot(gs[0])
    y = np.arange(3)[::-1]
    for yi, (k, lab) in zip(y, models):
        d = g[k]
        ax.barh(yi, d["via"], height=0.55, color=ORANGE, edgecolor="white", lw=0.8)
        ax.barh(yi, d["resid"], left=d["via"], height=0.55, color=BLUE, edgecolor="white", lw=0.8)
        ax.text(d["via"] / 2, yi, f"{d['via'] / d['total']:.0%}", ha="center", va="center", color="white", fontsize=6, fontweight="bold")
        ax.text(d["via"] + d["resid"] / 2, yi, f"{d['resid'] / d['total']:.0%}", ha="center", va="center", color="white", fontsize=6, fontweight="bold")
    ax.set_yticks(y); ax.set_yticklabels([m[1] for m in models])
    ax.set_xlim(0, 0.7); ax.set_xlabel("Lung cancer–COPD genetic correlation (standardised)")
    ax.tick_params(axis="y", length=0); ax.spines["left"].set_visible(False); xgrid(ax)
    h1 = plt.Rectangle((0, 0), 1, 1, color=ORANGE); h2_ = plt.Rectangle((0, 0), 1, 1, color=BLUE)
    ax.legend([h1, h2_], ["Through smoking liability", "Residual (beyond smoking)"], frameon=False,
              loc="lower center", bbox_to_anchor=(0.5, 1.0), ncol=2, handlelength=1, handleheight=0.8)
    ax.set_ylabel("Smoking measures adjusted for", labelpad=4)
    panel(ax, "a", dx=-0.5)

    ax = fig.add_subplot(gs[1])
    ax.axvline(0, color=INK, lw=0.5)
    for yi, (k, lab) in zip(y, models):
        d = g[k]
        lo, hi = d["resid"] - 1.96 * d["resid_se"], d["resid"] + 1.96 * d["resid_se"]
        ax.plot([lo, hi], [yi, yi], color=BLUE, lw=1.1, solid_capstyle="round")
        ax.plot(d["resid"], yi, "o", ms=3.5, color=BLUE, mec="white", mew=0.4)
        pstr = f"{d['p']:.1e}".replace("e-0", "×10$^{-").replace("e-", "×10$^{-") + "}$" if d["p"] < 0.001 else f"{d['p']:.3f}"
        ax.text(1.03, yi, f"P = {pstr}", va="center", fontsize=6, color=INK2, transform=ax.get_yaxis_transform())
    ax.set_yticks(y); ax.set_yticklabels([])
    ax.set_xlim(-0.05, 0.7); ax.set_xlabel("Residual genetic covariance (95% CI)")
    ax.tick_params(axis="y", length=0); xgrid(ax)
    panel(ax, "b", dx=-0.04)
    save(fig, "Figure2_genomic_sem_beyond_smoking")


# ---------------------------------------------------------------- Figure 3: ancestry
def figure3():
    pb = pd.read_csv("results/partb_risk_allele_freq.tsv", sep="\t")
    pu = read_panukb()
    AFR, EUR = ["YRI", "GWD", "MSL", "ESN", "LWK"], ["CEU", "GBR", "TSI"]

    fig = plt.figure(figsize=(FULL, 125 * MM))
    gs = fig.add_gridspec(2, 2, width_ratios=[1, 1.3], height_ratios=[1.15, 1], wspace=0.35, hspace=0.55)

    # a: per-variant scatter
    ax = fig.add_subplot(gs[0, 0])
    rare = pb.AFR < 0.01
    ax.plot([0, 1], [0, 1], color=GREY, lw=0.5, ls=(0, (3, 2)))
    ax.scatter(pb.EUR[~rare], pb.AFR[~rare], s=7, color=BLUE, alpha=0.85, lw=0, label="≥1% in African")
    ax.scatter(pb.EUR[rare], pb.AFR[rare], s=9, color=ORANGE, marker="D", lw=0, label="<1% in African")
    ax.set_xlim(0, 1); ax.set_ylim(0, 1); ax.set_aspect("equal")
    ax.set_xlabel("Risk-allele frequency, European"); ax.set_ylabel("Risk-allele frequency, African")
    ax.legend(frameon=False, loc="upper left", handletextpad=0.2, borderaxespad=0.1)
    ax.text(0.98, 0.03, f"n = {len(pb)} variants", transform=ax.transAxes, ha="right", fontsize=6, color=INK2)
    panel(ax, "a", dx=-0.22)

    # b: per-population distributions
    ax = fig.add_subplot(gs[0, 1])
    pops = EUR + AFR
    data = [pb[p].dropna().values for p in pops]
    bp = ax.boxplot(data, vert=True, widths=0.55, patch_artist=True, showfliers=False,
                    medianprops=dict(color=INK, lw=0.8), whiskerprops=dict(lw=0.5), capprops=dict(lw=0.5),
                    boxprops=dict(lw=0.5))
    for patch, p in zip(bp["boxes"], pops):
        patch.set_facecolor(BLUE if p in EUR else ORANGE); patch.set_alpha(0.35)
    rng = np.random.default_rng(1)
    for i, (p, v) in enumerate(zip(pops, data), 1):
        ax.scatter(i + rng.uniform(-0.15, 0.15, len(v)), v, s=2, color=BLUE if p in EUR else ORANGE, lw=0, alpha=0.8)
    ax.set_xticks(range(1, len(pops) + 1)); ax.set_xticklabels(pops, rotation=45, ha="right")
    ax.set_ylim(0, 1); ax.set_ylabel("Risk-allele frequency")
    ax.yaxis.grid(True, color=RULE, lw=0.4); ax.set_axisbelow(True)
    ax.text(2, 1.03, "European", ha="center", fontsize=6, color=BLUE, transform=ax.get_xaxis_transform())
    ax.text(6, 1.03, "African", ha="center", fontsize=6, color=ORANGE, transform=ax.get_xaxis_transform())
    panel(ax, "b", dx=-0.12)

    # c: Pan-UKB cases
    ax = fig.add_subplot(gs[1, :])
    y = np.arange(len(pu))[::-1].astype(float); h = 0.36
    ax.barh(y + h / 2, pu.eur, height=h, color=BLUE, edgecolor="white", lw=0.5, label="European")
    ax.barh(y - h / 2, pu.afr.fillna(0), height=h, color=ORANGE, edgecolor="white", lw=0.5, label="African")
    ax.set_xscale("log"); ax.set_xlim(10, 1e6)
    ax.xaxis.set_major_formatter(FuncFormatter(lambda v, _: f"{int(v):,}"))
    for yi, r in zip(y, pu.itertuples()):
        ax.text(r.eur * 1.15, yi + h / 2, f"{int(r.eur):,}" + ("" if r.eur_pass else " †"), va="center", fontsize=5.5, color=INK2)
        if pd.notna(r.afr):
            ax.text(r.afr * 1.15, yi - h / 2, f"{int(r.afr)}" + ("" if r.afr_pass else " †"), va="center", fontsize=5.5, color=INK2)
        else:
            ax.text(12, yi - h / 2, "not analysed", va="center", fontsize=5.5, color=INK2, fontstyle="italic")
    ax.set_yticks(y); ax.set_yticklabels(pu.label)
    ax.set_xlabel("Cases in Pan-UK Biobank (log scale)")
    ax.tick_params(axis="y", length=0); ax.spines["left"].set_visible(False)
    ax.xaxis.grid(True, color=RULE, lw=0.4); ax.set_axisbelow(True)
    ax.legend(frameon=False, loc="lower right", bbox_to_anchor=(1.0, 0.0), ncol=1, handlelength=1)
    ax.text(1.0, -0.28, "† fails Pan-UKB quality control", transform=ax.transAxes, ha="right", fontsize=5.5, color=INK2)
    panel(ax, "c", dx=-0.3)
    save(fig, "Figure3_african_ancestry_gap")


# ---------------------------------------------------------------- Supplementary
def figure_s1():
    rows = [(lab, read_munge(c)) for c, lab in ENDPOINTS]
    fig, ax = plt.subplots(figsize=(HALF * 1.4, 40 * MM))
    y = np.arange(len(rows))[::-1]
    parts = [("kept", "Retained", BLUE), ("maf", "MAF ≤ 1%", "#cfcfcf"), ("amb", "Indel or strand-ambiguous", "#a9a9a9"),
             ("missing", "Missing values", GREY), ("dup", "Duplicate rsID", INK2)]
    left = np.zeros(len(rows))
    for key, lab, col in parts:
        v = np.array([r[1][key] for r in rows]) / 1e6
        ax.barh(y, v, left=left, height=0.6, color=col, edgecolor="white", lw=0.5, label=lab)
        left += v
    for yi, (_, r) in zip(y, rows):
        ax.text(r["kept"] / 2e6, yi, f"{r['kept'] / 1e6:.2f} M", ha="center", va="center", color="white", fontsize=6, fontweight="bold")
    ax.set_yticks(y); ax.set_yticklabels([r[0] for r in rows]); ax.set_xlabel("Variants (millions)")
    ax.tick_params(axis="y", length=0); ax.spines["left"].set_visible(False); xgrid(ax)
    ax.legend(frameon=False, loc="upper center", bbox_to_anchor=(0.45, -0.32), ncol=3, handlelength=1)
    save(fig, "FigureS1_variant_qc")


def figure_s2():
    h2 = pd.DataFrame([(lab, *read_h2(c)) for c, lab in ENDPOINTS], columns=["lab", "h2", "se", "ic", "ics"])
    fig, ax = plt.subplots(figsize=(HALF, 40 * MM))
    y = np.arange(len(h2))[::-1]
    ax.axvline(1, color=GREY, lw=0.5, ls=(0, (3, 2)))
    ax.errorbar(h2.ic, y, xerr=1.96 * h2.ics, fmt="o", ms=3.5, color=BLUE, elinewidth=0.8, capsize=0)
    ax.set_yticks(y); ax.set_yticklabels(h2.lab); ax.set_xlabel("LDSC intercept (95% CI)")
    ax.set_xlim(0.98, max(h2.ic + 1.96 * h2.ics) + 0.02)
    ax.tick_params(axis="y", length=0); ax.spines["left"].set_visible(False); xgrid(ax)
    save(fig, "FigureS2_ldsc_intercepts")


if __name__ == "__main__":
    for f in (figure1, figure2, figure3, figure_s1, figure_s2):
        try:
            f()
        except Exception as e:
            print(f"SKIPPED {f.__name__}: {type(e).__name__}: {e}")
