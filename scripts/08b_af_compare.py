#!/usr/bin/env python
"""Risk-allele frequencies of lung carcinoma GWAS variants: 5 African vs 3 European 1000 Genomes populations."""
import pandas as pd
AFR, EUR = ["YRI", "GWD", "MSL", "ESN", "LWK"], ["CEU", "GBR", "TSI"]
lead = pd.read_csv("results/gwascat_lung_lead_snps.tsv", sep="\t")
af = pd.read_csv("results/1kg_lung_variant_af.tsv", sep="\t").rename(columns={"CHROM": "chrom", "POS": "pos"})
groups = pd.read_csv("data/1kg/groups.tsv", sep="\t", header=None, names=["sample", "pop"])
groups = groups[groups["sample"] != "NA18498"]   # absent from the GRCh38 release (see logs/08_1kg_freq.log)
n = groups["pop"].value_counts()
m = lead.merge(af, on=["chrom", "pos"], how="left")
def orient(r):
    if pd.isna(r.REF):
        return "not in 1000G"
    if r.risk_allele == r.ALT:
        return "alt"
    if r.risk_allele == r.REF:
        return "ref"
    return "allele mismatch"
m["match"] = m.apply(orient, axis=1)
ok = m[m.match.isin(["alt", "ref"])].copy()
for p in AFR + EUR:
    ok[p] = ok["AF_" + p].where(ok.match == "alt", 1 - ok["AF_" + p])
ok["AFR"] = sum(ok[p] * n[p] for p in AFR) / sum(n[p] for p in AFR)
ok["EUR"] = sum(ok[p] * n[p] for p in EUR) / sum(n[p] for p in EUR)
ok = ok.sort_values("p").drop_duplicates("rsid")
print("Sample sizes:", n.to_dict())
print("Match status (all 156 variants):", m.drop_duplicates("rsid").match.value_counts().to_dict())
print("Variants analysed:", len(ok))
print("Risk allele absent in all 5 AFR populations:", int((ok[AFR].max(axis=1) == 0).sum()))
print("Risk allele <1% in pooled AFR:", int((ok.AFR < 0.01).sum()), "| of which >=5% in EUR:", int(((ok.AFR < 0.01) & (ok.EUR >= 0.05)).sum()))
print("Absolute EUR-AFR difference >0.20:", int(((ok.EUR - ok.AFR).abs() > 0.20).sum()))
cols = ["rsid", "chrom", "pos", "risk_allele", "p", "study", "EUR", "AFR"] + AFR + EUR
ok[cols].to_csv("results/partb_risk_allele_freq.tsv", sep="\t", index=False, float_format="%.4f")
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
rare = ok.AFR < 0.01
fig, ax = plt.subplots(figsize=(6, 6))
ax.plot([0, 1], [0, 1], color="#999999", lw=1, ls="--")
ax.scatter(ok.EUR[~rare], ok.AFR[~rare], s=18, color="#1D4E89", label="Risk allele >=1% in AFR")
ax.scatter(ok.EUR[rare], ok.AFR[rare], s=24, color="#B4531A", marker="D", label="Risk allele <1% in AFR")
ax.set_xlabel("Risk-allele frequency, European (CEU, GBR, TSI)")
ax.set_ylabel("Risk-allele frequency, African (YRI, GWD, MSL, ESN, LWK)")
ax.set_xlim(0, 1); ax.set_ylim(0, 1); ax.legend(frameon=False, loc="upper left")
ax.set_title(f"Lung carcinoma GWAS variants (n = {len(ok)})")
fig.tight_layout(); fig.savefig("fig/partb_af_eur_vs_afr.png", dpi=200)
print("Saved results/partb_risk_allele_freq.tsv and fig/partb_af_eur_vs_afr.png")
