#!/usr/bin/env python
"""All Pan-UKB phenotypes resembling lung cancer or COPD, with AFR/EUR counts and QC status."""
import pandas as pd
pu = pd.read_csv("data/panukb/phenotype_manifest.tsv.bgz", sep="\t", compression="gzip", low_memory=False)
pat = r"lung|bronch|trachea|obstructive pulmonary|airway obstruction|emphysema|COPD"
hit = pu[pu.description.astype(str).str.contains(pat, case=False, regex=True)]
cols = ["trait_type", "phenocode", "description", "n_cases_AFR", "n_controls_AFR", "n_cases_EUR", "num_pops_pass_qc"]
cols = [c for c in cols if c in pu.columns]
hit = hit[cols].sort_values("n_cases_EUR", ascending=False)
print(len(hit), "matching phenotypes")
print(hit.head(25).to_string(index=False))
hit.to_csv("results/panukb_lung_copd_all_definitions.tsv", sep="\t", index=False)
