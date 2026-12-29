#!/usr/bin/env python3
"""
02c_combined_manhattan.py - one publication figure with the Manhattan plots of all six GWAS,
stacked (a-f), for the thesis. Run AFTER 02b_gwaslab_mqq.py (uses its lead-variant files).

- Reads the raw summary statistics (CHR, POS, P only) and results/gwaslab/lead_<trait>.tsv.
- Same y-axis rule as GWASLab: -log10(p) above 20 is shrunk by a factor of 10 (tick labels show true values).
- Labels only the 3 strongest lead variants per GWAS (by rsID; variants without rsID are skipped).
- Highlights the 15q25 (CHRNA5-A3-B4) region, chr15:78.4-78.8 Mb (GRCh38), in orange.
- Variants with p > 0.01 are thinned to 1 in 10 for plotting only (seed 1).
- Width 183 mm (double column), 600 dpi PNG + PDF + TIFF.

Run on a compute node (reads six large files, one at a time):
    conda activate gwaslab_rerun
    sbatch --job-name=manh6 --mem=48G --time=01:00:00 --output=logs/step02c.log \
      --wrap="source ~/.bashrc; conda activate gwaslab_rerun; cd ~/thesis_rerun; python scripts/02c_combined_manhattan.py"
Output: fig/gwaslab/Figure_Manhattan_6GWAS.{png,pdf,tif}
"""
import gzip, os
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

os.chdir(os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
OUT = "fig/gwaslab/Figure_Manhattan_6GWAS"
GWAS = [  # key, panel title, file, chr column, pos column, p column
    ("C3_BRONCHUS_LUNG_WIDE", "Lung cancer (FinnGen DF13)", "data/finngen/finngen_R13_C3_BRONCHUS_LUNG_WIDE.gz", "#chrom", "pos", "pval"),
    ("C3_LUNG_NONSMALL_WIDE", "Non-small cell lung cancer (FinnGen DF13)", "data/finngen/finngen_R13_C3_LUNG_NONSMALL_WIDE.gz", "#chrom", "pos", "pval"),
    ("J10_COPD", "COPD (FinnGen DF13)", "data/finngen/finngen_R13_J10_COPD.gz", "#chrom", "pos", "pval"),
    ("SMOKING_DEPEND", "Smoking dependency (FinnGen DF13)", "data/finngen/finngen_R13_SMOKING_DEPEND.gz", "#chrom", "pos", "pval"),
    ("GSCAN_SmkInit", "Smoking initiation (GSCAN 2022, EUR)", "data/gscan/GSCAN_SmkInit_2022_GWAS_SUMMARY_STATS_EUR.txt.gz", "CHR", "POS", "P"),
    ("GSCAN_CigDay", "Cigarettes per day (GSCAN 2022, EUR)", "data/gscan/GSCAN_CigDay_2022_GWAS_SUMMARY_STATS_EUR.txt.gz", "CHR", "POS", "P"),
]
BLUE, TEAL, ORANGE, INK, MUTED = "#1F6FA8", "#2A9D8F", "#E8711C", "#16324F", "#5C6B7A"
CUT, FACTOR, SIG = 20, 10, 5e-8
REGION = (15, 78_400_000, 78_800_000)
CHR_LEN = None    # cumulative offsets come from the FinnGen files (chr 1-22 + X); GSCAN has no X

plt.rcParams.update({"font.family": ["Liberation Sans", "DejaVu Sans"], "font.size": 6.5,
                     "axes.edgecolor": MUTED, "axes.labelcolor": INK, "xtick.color": MUTED,
                     "ytick.color": MUTED, "axes.linewidth": 0.6, "mathtext.default": "regular"})

def shrink(y):
    y = np.asarray(y, float)
    return np.where(y > CUT, CUT + (y - CUT) / FACTOR, y)

def load(path, c, p_, pv):
    d = pd.read_csv(path, sep="\t", usecols=[c, p_, pv], dtype={c: str}, low_memory=False)
    d.columns = ["chr", "pos", "p"]
    d["chr"] = d["chr"].str.replace("chr", "", regex=False).replace({"X": "23"})
    d["chr"] = pd.to_numeric(d["chr"], errors="coerce")
    d["p"] = pd.to_numeric(d["p"], errors="coerce")
    d = d.dropna()
    d = d[(d.p > 0) & (d.p <= 1) & (d.chr >= 1) & (d.chr <= 23)]
    d["chr"] = d["chr"].astype(int)
    rng = np.random.default_rng(1)
    return d[(d.p <= 0.01) | (rng.random(len(d)) < 0.1)]

fig, axes = plt.subplots(6, 1, figsize=(183 / 25.4, 230 / 25.4), sharex=True)
offs = sizes = None
for k, (ax, (key, title, path, c, p_, pv)) in enumerate(zip(axes, GWAS)):
    print(f"reading {key} ...", flush=True)
    d = load(path, c, p_, pv)
    if offs is None:                                   # x layout from the first (FinnGen) file: 1-22 + X
        sizes = d.groupby("chr").pos.max()
        offs = sizes.cumsum() - sizes
    d = d[d.chr.isin(offs.index)]
    x = d.pos.values + offs.reindex(d.chr).values
    y = shrink(-np.log10(d.p.values))
    col = np.where(d.chr.values % 2 == 1, BLUE, TEAL)
    inreg = (d.chr.values == REGION[0]) & (d.pos.values >= REGION[1]) & (d.pos.values <= REGION[2])
    col = np.where(inreg & (d.p.values < SIG), ORANGE, col)
    ax.scatter(x, y, c=col, s=0.6, linewidths=0, rasterized=True)
    ax.axhline(-np.log10(SIG), color="#9AA6B2", lw=0.5, ls="--")
    # y ticks on the true scale
    ymax = y.max() * 1.12
    ticks, last = [], -99
    for t in [0, 5, 10, 15, 20, 60, 100, 150, 200, 250, 300]:   # keep ticks >= 3.5 units apart after shrinking
        if shrink(t) <= ymax and shrink(t) - last >= 3.5:
            ticks.append(t); last = float(shrink(t))
    ax.set_yticks(shrink(ticks)); ax.set_yticklabels([str(t) for t in ticks])
    if ymax > CUT:
        ax.axhline(CUT, color="#D5DDE3", lw=0.5)
    ax.set_ylim(0, max(ymax, 9.5))
    # labels: top 3 lead variants with an rsID
    lead = pd.read_csv(f"results/gwaslab/lead_{key}.tsv", sep="\t")
    lead = lead[lead.rsID.astype(str).str.startswith("rs")].sort_values("P").head(3)
    for _, r in lead.iterrows():
        ch = 23 if str(r.CHR) in ("23", "X") else int(r.CHR)
        if ch not in offs.index: continue
        lx, ly = r.POS + offs[ch], shrink(-np.log10(max(r.P, 1e-308)))
        ax.annotate(r.rsID, (lx, ly), xytext=(4, 1), textcoords="offset points", fontsize=5.5, color=INK,
                    fontweight="bold" if (ch == 15 and REGION[1] <= r.POS <= REGION[2]) else "normal")
    ax.text(0.0, 1.02, "abcdef"[k], transform=ax.transAxes, fontsize=8.5, fontweight="bold", color=INK, va="bottom")
    ax.text(0.025, 1.02, title, transform=ax.transAxes, fontsize=7, fontweight="bold", color=INK, va="bottom")
    ax.set_ylabel(r"$-\log_{10}(p)$", fontsize=6.5)
    for s in ("top", "right"): ax.spines[s].set_visible(False)
    del d
mids = offs + sizes / 2
axes[-1].set_xticks(mids.values)
axes[-1].set_xticklabels(["X" if c == 23 else (str(c) if c <= 16 or c % 2 == 0 else "") for c in mids.index], fontsize=5.5)
axes[-1].set_xlim(0, (offs + sizes).max())
axes[-1].set_xlabel("Chromosome")
fig.text(0.99, 0.003, "Orange: genome-wide significant variants in 15q25 (CHRNA5-A3-B4), chr15:78.4–78.8 Mb. "
         "Dashed line: p = 5×10⁻⁸. Values above 20 compressed 10-fold.", ha="right", fontsize=5.2, color=MUTED)
fig.tight_layout(h_pad=0.9, rect=(0, 0.012, 1, 1))
fig.savefig(OUT + ".png", dpi=600); fig.savefig(OUT + ".pdf", dpi=600)
fig.savefig(OUT + ".tif", dpi=600, pil_kwargs={"compression": "tiff_lzw"})
print("saved", OUT + ".png/.pdf/.tif")
