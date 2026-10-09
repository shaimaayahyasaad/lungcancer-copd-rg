#!/usr/bin/env python
"""Keep SNPs in the LD reference whose allele pair is identical in all munged
files. Removes multi-allelic rsIDs whose surviving row differs between traits."""
import pandas as pd
traits = ["C3_BRONCHUS_LUNG_WIDE", "C3_LUNG_NONSMALL_WIDE", "J10_COPD", "SMOKING_DEPEND", "GSCAN_SmkInit", "GSCAN_CigDay"]
ref = set(pd.read_csv("ref/UKBB.EUR.rsid.l2.ldscore.gz", sep=r"\s+", usecols=["SNP"]).SNP)
dfs = {}
for t in traits:
    d = pd.read_csv(f"munged/{t}.sumstats.gz", sep="\t")
    d = d[d.SNP.isin(ref)].dropna(subset=["A1", "A2"])
    d["pair"] = ["".join(sorted(p)) for p in zip(d.A1, d.A2)]
    dfs[t] = d
    print(t, "SNPs in LD reference:", len(d))
pairs = pd.concat([dfs[t].set_index("SNP").pair.rename(t) for t in traits], axis=1, join="inner")
ok = pairs.nunique(axis=1) == 1
keep = set(pairs.index[ok])
print("SNPs in all files:", len(pairs), "| matching alleles:", len(keep), "| dropped:", int((~ok).sum()))
for t in traits:
    out = dfs[t][dfs[t].SNP.isin(keep)].drop(columns="pair")
    out.to_csv(f"munged/{t}.harm.sumstats.gz", sep="\t", index=False, compression="gzip")
    print(t, "written:", len(out))
