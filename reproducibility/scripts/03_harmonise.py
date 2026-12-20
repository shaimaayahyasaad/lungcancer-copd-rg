#!/usr/bin/env python
"""03_harmonise.py - common SNP set for all six traits (Methods 2.3).

Keeps SNPs that are in the Pan-UKB EUR LD reference and present in every munged file
with the same unordered allele pair. This removes multi-allelic rsIDs whose surviving
row differs between traits, which would otherwise stop ldsc.py --rg.
Writes munged/<trait>.harm.sumstats.gz and results/harmonisation_summary.tsv.
"""
import pandas as pd

TRAITS = ["C3_BRONCHUS_LUNG_WIDE", "C3_LUNG_NONSMALL_WIDE", "J10_COPD", "SMOKING_DEPEND",
          "GSCAN_SmkInit", "GSCAN_CigDay"]
ref_snps = set(pd.read_csv("ref/UKBB.EUR.rsid.l2.ldscore.gz", sep=r"\s+", usecols=["SNP"]).SNP)

data, pairs = {}, []
for t in TRAITS:
    d = pd.read_csv(f"munged/{t}.sumstats.gz", sep="\t", dtype={"SNP": str, "A1": str, "A2": str})
    d = d[d.SNP.isin(ref_snps)].dropna(subset=["A1", "A2"])
    pair = pd.Series(["".join(sorted(ab)) for ab in zip(d.A1, d.A2)], index=d.SNP.values, name=t)
    data[t], pairs = d, pairs + [pair]
    print(f"{t}: {len(d):,} SNPs in the LD reference")

p = pd.concat(pairs, axis=1, join="inner")
same = p.nunique(axis=1) == 1
keep = set(p.index[same])
print(f"SNPs in all six files: {len(p):,} | identical alleles: {len(keep):,} | dropped: {int((~same).sum())}")

rows = []
for t in TRAITS:
    out = data[t][data[t].SNP.isin(keep)]
    out.to_csv(f"munged/{t}.harm.sumstats.gz", sep="\t", index=False, compression="gzip")
    rows.append((t, len(data[t]), len(out)))
pd.DataFrame(rows, columns=["trait", "in_ld_reference", "harmonised"]).to_csv(
    "results/harmonisation_by_trait.tsv", sep="\t", index=False)
pd.DataFrame([{"snps_in_all_files": len(p), "snps_kept": len(keep), "snps_dropped": int((~same).sum())}]).to_csv(
    "results/harmonisation_summary.tsv", sep="\t", index=False)
