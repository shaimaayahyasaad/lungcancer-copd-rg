#!/usr/bin/env python
"""13_compare_with_thesis.py - every re-run number next to the thesis value.

MATCH: identical at the precision the thesis printed (LDSC 4 decimals: |difference| <= 0.00005;
counts exactly; Genomic SEM to 4 significant digits). ADMIXTURE components can come out in a
different order, so the K=4 columns are matched to the thesis columns before comparing.
The live GWAS Catalog count is expected to differ if the Catalog has been updated since the thesis.
Writes results/reproducibility_report.csv.
"""
import itertools, subprocess, sys
import numpy as np, pandas as pd

subprocess.run([sys.executable, "scripts/extract_values.py", "results", "results/rerun_values.csv"], check=True)
exp = pd.read_csv("expected/thesis_values.csv")
new = pd.read_csv("results/rerun_values.csv")

# ADMIXTURE K=4: relabel re-run components to best match the thesis components
k4 = "2.9 population structure (K=4 means)"
e4 = exp[exp.step == k4].pivot(index="item", columns="metric", values="value")
n4 = new[new.step == k4].pivot(index="item", columns="metric", values="value")
if len(n4) and len(e4):
    n4 = n4.reindex(e4.index)
    best = min(itertools.permutations(n4.columns),
               key=lambda p: np.nansum(np.abs(n4[list(p)].values - e4.values)))
    rename = dict(zip(best, e4.columns))
    new.loc[new.step == k4, "metric"] = new.loc[new.step == k4, "metric"].map(rename)
    print("ADMIXTURE K=4 components matched (re-run -> thesis):", rename)

rep = exp.merge(new[["step", "item", "metric", "value"]].rename(columns={"value": "rerun"}),
                on=["step", "item", "metric"], how="left").rename(columns={"value": "thesis"})
rep["difference"] = rep.rerun - rep.thesis
def status(r):
    if pd.isna(r.rerun): return "NOT RUN"
    if r.decimals < 0:   # 4 significant digits
        ok = abs(r.difference) <= 0.5 * 10 ** (np.floor(np.log10(abs(r.thesis))) - 3) + 1e-12 if r.thesis != 0 else r.rerun == 0
    else:
        ok = abs(r.difference) <= 0.5 * 10 ** (-r.decimals) + 1e-9
    return "MATCH" if ok else "DIFFERENT"
rep["status"] = rep.apply(status, axis=1)
rep.to_csv("results/reproducibility_report.csv", index=False)

print("\nReproducibility of Chapter 2: re-run vs thesis\n")
print(pd.crosstab(rep.step, rep.status).to_string())
d = rep[rep.status == "DIFFERENT"]
if len(d):
    print("\nValues that differ:")
    print(d[["step", "item", "metric", "thesis", "rerun", "difference"]].to_string(index=False))
else:
    print("\nEvery number that was re-run matches the thesis.")
print("\nFull table: results/reproducibility_report.csv")
