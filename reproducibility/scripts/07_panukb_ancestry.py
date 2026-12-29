#!/usr/bin/env python
"""07_panukb_ancestry.py - lung cancer and COPD data by ancestry in Pan-UK Biobank (Methods 2.7).

(a) phecodes 165.1 (lung cancer) and 496 (COPD): cases per ancestry and QC status
(b) every phenotype whose description resembles lung cancer or COPD: AFR/EUR counts, QC
"""
import pandas as pd

pu = pd.read_csv("data/panukb/phenotype_manifest.tsv.bgz", sep="\t", compression="gzip", low_memory=False)
print(f"{len(pu):,} phenotypes in the manifest")
pops = ["AFR", "AMR", "CSA", "EAS", "EUR", "MID"]
case_cols = [c for c in pu.columns if c.startswith("n_cases_") and c.split("_")[-1] in pops]
qc_cols = [c for c in pu.columns if "pass_qc" in c]
a = pu[(pu.trait_type == "phecode") & pu.phenocode.astype(str).isin(["165.1", "496"])]
a = a[["phenocode", "description"] + case_cols + qc_cols]
a.to_csv("results/panukb_case_counts_by_ancestry.tsv", sep="\t", index=False)
print(a.to_string(index=False))

pat = r"lung|bronch|trachea|obstructive pulmonary|airway obstruction|emphysema|COPD"
cols = [c for c in ["trait_type", "phenocode", "description", "n_cases_AFR", "n_controls_AFR",
                    "n_cases_EUR", "num_pops_pass_qc"] if c in pu.columns]
b = pu[pu.description.astype(str).str.contains(pat, case=False, regex=True)][cols]
b = b.sort_values("n_cases_EUR", ascending=False, kind="stable")
b.to_csv("results/panukb_lung_copd_all_definitions.tsv", sep="\t", index=False)
print(f"\n{len(b)} matching phenotypes"); print(b.head(25).to_string(index=False))
