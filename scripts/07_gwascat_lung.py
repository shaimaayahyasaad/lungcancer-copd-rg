#!/usr/bin/env python
"""GWAS Catalog lung carcinoma associations -> genome-wide significant single-SNP lead variants."""
import json, time, urllib.request
import pandas as pd
base = "https://www.ebi.ac.uk/gwas/rest/api/v2/associations?efo_trait=lung%20carcinoma&size=200&page="
rows, page = [], 0
while True:
    d = json.load(urllib.request.urlopen(base + str(page), timeout=180))
    recs = d.get("_embedded", {}).get("associations", [])
    if page == 0 and recs:
        print("Fields in a record:", sorted(recs[0].keys()))
    for r in recs:
        sa, loc = r.get("snp_allele") or [], r.get("locations") or []
        if len(sa) != 1 or len(loc) != 1 or ":" not in loc[0]:
            continue
        chrom, pos = loc[0].split(":", 1)
        rows.append({"rsid": sa[0].get("rs_id"), "risk_allele": sa[0].get("effect_allele"),
                     "chrom": chrom, "pos": pos, "p": r.get("p_value"),
                     "study": r.get("accession_id"), "pmid": r.get("pubmed_id")})
    total = d["page"]["totalPages"]
    print(f"page {page + 1}/{total}: {len(recs)} records")
    page += 1
    if page >= total:
        break
    time.sleep(0.5)
df = pd.DataFrame(rows)
print("Single-SNP associations:", len(df), "| with p-value:", int(df.p.notna().sum()))
df["p"] = pd.to_numeric(df.p, errors="coerce")
df = df[(df.p <= 5e-8) & df.chrom.isin([str(i) for i in range(1, 23)]) & df.risk_allele.isin(list("ACGT"))].copy()
df["chrom"] = df.chrom.astype(int)
df["pos"] = df.pos.astype(int)
lead = df.sort_values("p").drop_duplicates("rsid").sort_values(["chrom", "pos"])
lead.to_csv("results/gwascat_lung_lead_snps.tsv", sep="\t", index=False)
print("Genome-wide significant unique variants:", len(lead), "from", lead.study.nunique(), "studies")
print(lead.head(10).to_string(index=False))
