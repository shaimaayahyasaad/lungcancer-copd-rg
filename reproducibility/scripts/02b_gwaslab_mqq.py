#!/usr/bin/env python3
"""
02b_gwaslab_mqq.py - Manhattan + QQ plots and lead variants for the six GWAS with GWASLab
(https://cloufield.github.io/gwaslab/), following its standard workflow:

    gl.Sumstats(...)  ->  basic_check()  ->  get_lead()  ->  plot_mqq()

basic_check() is GWASLab's standardization/normalization pipeline:
fix_id -> fix_chr -> fix_pos -> fix_allele -> normalize_allele -> check_sanity
-> check_data_consistency -> sort_coordinate -> sort_column.
It is run with its defaults (remove=False, remove_dup=False, normalize=True), so it
only flags problems in the STATUS column and removes nothing.

Input: the RAW downloaded summary statistics (the munged LDSC files have no CHR/POS).

Environment (once, on the login node):
    conda create -n gwaslab_rerun -c conda-forge python=3.12 -y
    conda activate gwaslab_rerun
    pip install -U gwaslab

Run (on a compute node; a 21-million-row FinnGen file needs a lot of memory):
    conda activate gwaslab_rerun
    srun --mem=64G --cpus-per-task=4 --time=04:00:00 python scripts/02b_gwaslab_mqq.py J10_COPD
    srun --mem=64G --cpus-per-task=4 --time=12:00:00 python scripts/02b_gwaslab_mqq.py      # all six

Outputs:
    fig/gwaslab/mqq_<trait>.png            Manhattan + QQ (600 dpi)
    results/gwaslab/lead_<trait>.tsv       lead variants (p < 5e-8, 500 kb windows)
    results/gwaslab/summary.tsv            variants, lambda GC, n GWS variants, n leads, top leads
    logs/gwaslab_<trait>.log               GWASLab's own log (every step and count)
"""
import os, sys, time
import numpy as np
import pandas as pd
from scipy import stats
import gwaslab as gl

os.chdir(os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
for d in ("fig/gwaslab", "results/gwaslab", "logs"):
    os.makedirs(d, exist_ok=True)
THREADS = int(os.environ.get("SLURM_CPUS_PER_TASK", os.environ.get("THREADS", 2)))
SIG = 5e-8
COLORS = ["#1F6FA8", "#2A9D8F"]          # same blue/teal as the thesis figures

# Column mapping. FinnGen: beta refers to alt -> ea = alt, nea = ref. GRCh38.
FINNGEN = dict(rsid="rsids", chrom="#chrom", pos="pos", ea="alt", nea="ref",
               eaf="af_alt", beta="beta", se="sebeta", p="pval", build="38")
# GSCAN 2022: BETA refers to EFFECT_ALLELE; per-variant N.
# GSCAN_BUILD: check before the final run (see README note below); "19" = GRCh37.
GSCAN_BUILD = os.environ.get("GSCAN_BUILD", "38")   # chr15 leads at 78.57 Mb = GRCh38
GSCAN = dict(rsid="RSID", chrom="CHR", pos="POS", ea="EFFECT_ALLELE", nea="OTHER_ALLELE",
             eaf="AF_1000G", beta="BETA", se="SE", p="P", n="N", build=GSCAN_BUILD)

GWAS = {
    "C3_BRONCHUS_LUNG_WIDE": ("Lung cancer (FinnGen DF13)", "data/finngen/finngen_R13_C3_BRONCHUS_LUNG_WIDE.gz", FINNGEN),
    "C3_LUNG_NONSMALL_WIDE": ("Non-small cell lung cancer (FinnGen DF13)", "data/finngen/finngen_R13_C3_LUNG_NONSMALL_WIDE.gz", FINNGEN),
    "J10_COPD":              ("COPD (FinnGen DF13)", "data/finngen/finngen_R13_J10_COPD.gz", FINNGEN),
    "SMOKING_DEPEND":        ("Smoking dependency (FinnGen DF13)", "data/finngen/finngen_R13_SMOKING_DEPEND.gz", FINNGEN),
    "GSCAN_SmkInit":         ("Smoking initiation (GSCAN 2022, EUR)", "data/gscan/GSCAN_SmkInit_2022_GWAS_SUMMARY_STATS_EUR.txt.gz", GSCAN),
    "GSCAN_CigDay":          ("Cigarettes per day (GSCAN 2022, EUR)", "data/gscan/GSCAN_CigDay_2022_GWAS_SUMMARY_STATS_EUR.txt.gz", GSCAN),
}

print(f"GWASLab version: {getattr(gl, '__version__', 'unknown')} | threads: {THREADS}")
todo = sys.argv[1:] or list(GWAS)
rows = []
for t in todo:
    title, path, cols = GWAS[t]
    t0 = time.time()
    print(f"\n===== {t}: {path} =====")
    ss = gl.Sumstats(path, sep="\t", verbose=True, **cols)

    # 1. Standardization / normalization (GWASLab defaults: flag, do not remove)
    ss.basic_check(threads=THREADS)

    # 2. Lambda GC on all variants with a valid p-value
    p = pd.to_numeric(ss.data["P"], errors="coerce")
    p = p[(p > 0) & (p <= 1)]
    lam = float(np.median(stats.chi2.isf(p, 1)) / stats.chi2.ppf(0.5, 1))

    # 3. Lead variants: smallest p in each 500 kb window, p < 5e-8
    lead = ss.get_lead(sig_level=SIG, windowsizekb=500)
    lead.to_csv(f"results/gwaslab/lead_{t}.tsv", sep="\t", index=False)

    # 4. Manhattan + QQ
    ss.plot_mqq(mode="mqq", skip=2, cut=20, sig_level=SIG, anno="rsID", anno_style="right",
                windowsizekb=500, colors=COLORS, title=title,
                fig_kwargs={"figsize": (15, 5), "dpi": 300},
                save=f"fig/gwaslab/mqq_{t}.png", save_kwargs={"dpi": 600})

    ss.log.save(f"logs/gwaslab_{t}.log")
    top = lead.sort_values("P").head(5) if len(lead) else lead
    rows.append({"gwas": t, "variants": len(ss.data), "lambda_gc": round(lam, 4),
                 "n_gws_variants": int((p < SIG).sum()), "n_leads_500kb": len(lead),
                 "top5_leads": "; ".join(f"{r.get('rsID', r.get('SNPID'))} (chr{r['CHR']}:{r['POS']}, p={r['P']:.1e})"
                                         for _, r in top.iterrows()),
                 "minutes": round((time.time() - t0) / 60, 1)})
    print(f"{t}: {len(ss.data):,} variants | lambda GC {lam:.3f} | {rows[-1]['n_gws_variants']:,} GWS | {len(lead)} leads")
    del ss

f = "results/gwaslab/summary.tsv"
out = pd.DataFrame(rows)
if os.path.exists(f):
    old = pd.read_csv(f, sep="\t")
    out = pd.concat([old[~old.gwas.isin(todo)], out], ignore_index=True)
out.to_csv(f, sep="\t", index=False)
print("\n" + out.drop(columns="top5_leads").to_string(index=False))
