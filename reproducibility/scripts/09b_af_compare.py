#!/usr/bin/env python
"""09b_af_compare.py <today|thesis> - orient frequencies to the GWAS risk allele and summarise.

Matching on chromosome and position; a record is used when the risk allele equals its ALT
(frequency = AF) or REF (frequency = 1 - AF). One row per rsID (smallest p first).
Pooled AFR / EUR frequencies are weighted by the number of genotyped samples per population.
"""
import sys
import pandas as pd

which = sys.argv[1]
AFR, EUR = ["YRI", "GWD", "MSL", "ESN", "LWK"], ["CEU", "GBR", "TSI"]
lead = pd.read_csv("results/gwascat_lung_lead_snps.tsv" if which == "today" else "expected/thesis_gwascat_lead_snps.tsv", sep="\t")
af = pd.read_csv(f"results/1kg_lung_variant_af_{which}.tsv", sep="\t").rename(columns={"CHROM": "chrom", "POS": "pos"})
groups = pd.read_csv("data/1kg/groups.tsv", sep="\t", header=None, names=["sample", "pop"])
# samples present in the GRCh38 release (written by 09_1kg_frequencies.sh; NA18498 is missing from it)
present = set(pd.read_csv("data/1kg/samples_in_release.txt", header=None)[0])
groups = groups[groups["sample"].isin(present)]
n = groups["pop"].value_counts()

m = lead.merge(af, on=["chrom", "pos"], how="left")
def orient(r):
    if pd.isna(r.REF): return "not in 1000G"
    if r.risk_allele == r.ALT: return "alt"
    if r.risk_allele == r.REF: return "ref"
    return "allele mismatch"
m["match"] = m.apply(orient, axis=1)
ok = m[m.match.isin(["alt", "ref"])].copy()
for p in AFR + EUR:
    ok[p] = ok["AF_" + p].where(ok.match == "alt", 1 - ok["AF_" + p])
ok["AFR"] = sum(ok[p] * n[p] for p in AFR) / sum(n[p] for p in AFR)
ok["EUR"] = sum(ok[p] * n[p] for p in EUR) / sum(n[p] for p in EUR)
ok = ok.sort_values("p", kind="stable").drop_duplicates("rsid")

status = m.drop_duplicates("rsid").match.value_counts().to_dict()
summary = {
    "variants_in_list": lead.rsid.nunique(), "not_in_1000G": status.get("not in 1000G", 0),
    "allele_mismatch": status.get("allele mismatch", 0), "analysed": len(ok),
    "absent_all_AFR": int((ok[AFR].max(axis=1) == 0).sum()), "AFR_below_1pct": int((ok.AFR < 0.01).sum()),
    "of_which_EUR_5pct": int(((ok.AFR < 0.01) & (ok.EUR >= 0.05)).sum()),
    "diff_above_0.20": int(((ok.EUR - ok.AFR).abs() > 0.20).sum())}
print(f"\n=== {which} list ===\nSamples genotyped per population: {n.to_dict()}")
for k, v in summary.items(): print(f"  {k}: {v}")
pd.DataFrame([summary]).to_csv(f"results/partb_summary_{which}.tsv", sep="\t", index=False)
cols = ["rsid", "chrom", "pos", "risk_allele", "p", "study", "EUR", "AFR"] + AFR + EUR
ok[cols].to_csv(f"results/partb_risk_allele_freq_{which}.tsv", sep="\t", index=False, float_format="%.4f")
