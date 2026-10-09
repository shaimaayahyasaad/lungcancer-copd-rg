#!/usr/bin/env python
"""Pan-UKB case counts by ancestry for lung cancer (phecode 165.1) and COPD (phecode 496)."""
import pandas as pd
pu = pd.read_csv("data/panukb/phenotype_manifest.tsv.bgz", sep="\t", compression="gzip", low_memory=False)
print(len(pu), "phenotypes in manifest")
case_cols = [c for c in pu.columns if c.startswith("n_cases_") and c.split("_")[-1] in ("AFR","AMR","CSA","EAS","EUR","MID")]
qc_cols = [c for c in pu.columns if "pass_qc" in c]
sel = pu[(pu.trait_type == "phecode") & (pu.phenocode.astype(str).isin(["165.1", "496"]))]
out = sel[["phenocode", "description"] + case_cols + qc_cols]
print(out.to_string(index=False))
out.to_csv("results/panukb_case_counts_by_ancestry.tsv", sep="\t", index=False)
print("Link columns:", [c for c in pu.columns if "link" in c or "aws" in c])
