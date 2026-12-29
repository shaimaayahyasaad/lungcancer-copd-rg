#!/usr/bin/env python
"""extract_values.py <results_dir> <out.csv>

Reads every reported number from a results folder (LDSC logs, Genomic SEM output, Pan-UKB,
Part B and population-structure tables) into one long table:
step, item, metric, value, decimals (decimals = precision the number was printed with).
Used once to build expected/thesis_values.csv and again by 13_compare_with_thesis.py.
"""
import os, re, sys, glob
import pandas as pd

R, OUT = sys.argv[1], sys.argv[2]
rows = []
def add(step, item, metric, text, dec=None):
    text = str(text).strip()
    if text in ("", "nan", "NA", "None"): return
    if dec is None:
        dec = len(text.split(".")[1]) if ("." in text and "e" not in text.lower()) else 0
    rows.append((step, item, metric, float(text), dec))
def f(name): return os.path.join(R, name)

# 2.1 endpoints
if os.path.exists(f("finngen_R13_endpoints.tsv")):
    for _, r in pd.read_csv(f("finngen_R13_endpoints.tsv"), sep="\t").iterrows():
        add("2.1 data", r.phenocode, "cases", r.num_cases); add("2.1 data", r.phenocode, "controls", r.num_controls)

# 2.2 munging (munge_sumstats.py log lines)
pats = {"read": r"Read (\d+) SNPs", "removed_missing": r"Removed (\d+) SNPs with missing",
        "removed_maf": r"Removed (\d+) SNPs with MAF", "removed_p": r"Removed (\d+) SNPs with out-of-bounds",
        "removed_not_snp_or_ambiguous": r"Removed (\d+) variants that were not SNPs",
        "removed_duplicated": r"Removed (\d+) SNPs with duplicated", "written": r"Writing summary statistics for (\d+)",
        "mean_chisq": r"Mean chi\^2 = ([0-9.]+)"}
if os.path.exists(f("munge_qc_summary.txt")):
    cur, seen = None, set()
    for line in open(f("munge_qc_summary.txt")):
        line = line.rstrip("\n")
        m = re.match(r"^=== (.*) ===$", line)
        if m: cur = m.group(1); continue
        m = re.match(r"^munged/(GSCAN_\w+)\.log:(.*)$", line)
        item, txt = (m.group(1), m.group(2)) if m else (cur, line)
        for k, p in pats.items():
            mm = re.match("^" + p, txt)
            if mm and (item, k) not in seen:
                seen.add((item, k)); add("2.2 munging", item, k, mm.group(1), 3 if k == "mean_chisq" else 0)

# 2.3 harmonisation and 2.4 heritability (LDSC prints 4 decimals, trailing zeros dropped)
if os.path.exists(f("harmonisation_summary.tsv")):
    h = pd.read_csv(f("harmonisation_summary.tsv"), sep="\t").iloc[0]
    add("2.3 harmonisation", "all six traits", "snps_kept", int(h.snps_kept)); add("2.3 harmonisation", "all six traits", "snps_dropped", int(h.snps_dropped))
for p in sorted(glob.glob(f("h2_*.log"))):
    t, x = os.path.basename(p)[3:-4], open(p).read()
    m = re.search(r"After merging with reference panel LD, (\d+) SNPs", x)
    if m: add("2.3 harmonisation", t, "snps_after_merge_with_LD", m.group(1))
    for metric, pat in [("h2", r"Total Observed scale h2: ([-\d.e]+) \(([-\d.e]+)\)"), ("intercept", r"Intercept: ([-\d.e]+) \(([-\d.e]+)\)"),
                        ("ratio", r"Ratio: ([-\d.e]+) \(([-\d.e]+)\)")]:
        m = re.search(pat, x)
        if m: add("2.4 heritability", t, metric, m.group(1), 4); add("2.4 heritability", t, metric + "_se", m.group(2), 4)
    for metric, pat in [("lambda_gc", r"Lambda GC: ([-\d.e]+)"), ("mean_chisq", r"Mean Chi\^2: ([-\d.e]+)")]:
        m = re.search(pat, x)
        if m: add("2.4 heritability", t, metric, m.group(1), 4)

# 2.5 genetic correlation
for p in sorted(glob.glob(f("rg_*.log"))):
    lines = open(p).read().splitlines()
    if not any("Summary of Genetic Correlation Results" in l for l in lines): continue
    i = [k for k, l in enumerate(lines) if "Summary of Genetic Correlation Results" in l][0]
    tab = []
    for l in lines[i + 1:]:
        if not l.strip(): break
        tab.append(l.split())
    hdr = tab[0]
    for r in tab[1:]:
        d = dict(zip(hdr, r))
        name = lambda s: re.sub(r"^munged/|\.harm\.sumstats\.gz$", "", s)
        for k in ["rg", "se", "z", "h2_obs", "h2_obs_se", "h2_int", "h2_int_se", "gcov_int", "gcov_int_se"]:
            add("2.5 genetic correlation", f"{name(d['p1'])} ~ {name(d['p2'])}", k, d[k], 4)

# 2.6 Genomic SEM
if os.path.exists(f("gsem_ldsc_ldsc.log")):
    for l in sorted(set(open(f("gsem_ldsc_ldsc.log")).read().splitlines())):
        m = re.match(r"Genetic Correlation between (\w+) and (\w+): ([-\d.]+) \(([-\d.]+)\)", l.strip())
        if m:
            add("2.6 Genomic SEM", f"{m.group(1)} ~ {m.group(2)}", "ldsc_rg", m.group(3), 4)
            add("2.6 Genomic SEM", f"{m.group(1)} ~ {m.group(2)}", "ldsc_rg_se", m.group(4), 4)
for mdl in ["smoking_initiation", "cigs_per_day", "both"]:
    if os.path.exists(f(f"gsem_{mdl}.tsv")):
        g = pd.read_csv(f(f"gsem_{mdl}.tsv"), sep="\t", dtype=str)
        r = g[(g.lhs == "LC") & (g.op == "~~") & (g.rhs == "COPD")].iloc[0]
        for c in ["STD_Genotype", "STD_Genotype_SE", "p_value"]:
            rows.append(("2.6 Genomic SEM", f"model {mdl}: LC ~~ COPD", c, float(r[c]), -1))   # -1: compare to 4 significant digits

# 2.7 Pan-UKB
if os.path.exists(f("panukb_lung_copd_all_definitions.tsv")):
    for _, r in pd.read_csv(f("panukb_lung_copd_all_definitions.tsv"), sep="\t").iterrows():
        for c in ["n_cases_AFR", "n_controls_AFR", "n_cases_EUR", "num_pops_pass_qc"]:
            if c in r and pd.notna(r[c]): add("2.7 Pan-UKB", f"{r.trait_type} {r.phenocode} {r.description}", c, int(r[c]))

# 2.8 GWAS Catalog and Part B (thesis list)
if os.path.exists(f("gwascat_lung_lead_snps.tsv")):
    g = pd.read_csv(f("gwascat_lung_lead_snps.tsv"), sep="\t")
    add("2.8 GWAS Catalog (live query)", "lung carcinoma", "variants", len(g)); add("2.8 GWAS Catalog (live query)", "lung carcinoma", "studies", g.study.nunique())
if os.path.exists(f("partb_summary_thesis.tsv")):
    s = pd.read_csv(f("partb_summary_thesis.tsv"), sep="\t").iloc[0]
    for k in ["not_in_1000G", "allele_mismatch", "analysed", "absent_all_AFR", "AFR_below_1pct", "of_which_EUR_5pct", "diff_above_0.20"]:
        add("2.8 Part B (thesis variant list)", "risk-allele frequencies", k, int(s[k]))
if os.path.exists(f("partb_risk_allele_freq_thesis.tsv")):
    for _, r in pd.read_csv(f("partb_risk_allele_freq_thesis.tsv"), sep="\t", dtype={"EUR": str, "AFR": str}).iterrows():
        add("2.8 Part B per variant", r.rsid, "EUR", r.EUR, 4); add("2.8 Part B per variant", r.rsid, "AFR", r.AFR, 4)

# 2.9 population structure
if os.path.exists(f("popgen/popgen_counts.tsv")):
    for _, r in pd.read_csv(f("popgen/popgen_counts.tsv"), sep="\t").iterrows(): add("2.9 population structure", "1000 Genomes", r.metric, int(r.value))
if os.path.exists(f("popgen/pca.eigenval")):
    v = [float(l) for l in open(f("popgen/pca.eigenval")) if l.strip()]
    for i, x in enumerate(v[:3]): add("2.9 population structure", f"PC{i+1}", "pct_of_top10_variance", f"{100 * x / sum(v):.1f}", 1)
if os.path.exists(f("popgen/admixture/cv_errors.txt")):
    for l in open(f("popgen/admixture/cv_errors.txt")):
        m = re.search(r"K=(\d+)\): ([\d.]+)", l)
        if m: add("2.9 population structure", f"ADMIXTURE K={m.group(1)}", "cv_error", m.group(2), 5)
if os.path.exists(f("popgen/admixture_K4_means.tsv")):
    q = pd.read_csv(f("popgen/admixture_K4_means.tsv"), sep="\t", index_col=0)
    for pop, r in q.iterrows():
        for c in q.columns: add("2.9 population structure (K=4 means)", pop, c, f"{r[c]:.3f}", 3)

pd.DataFrame(rows, columns=["step", "item", "metric", "value", "decimals"]).to_csv(OUT, index=False)
print(f"{len(rows)} values written to {OUT}")
