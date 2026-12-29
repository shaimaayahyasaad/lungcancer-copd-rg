#!/usr/bin/env python
"""08_gwas_catalog.py - genome-wide significant lung carcinoma risk variants (Methods 2.8).

NHGRI-EBI GWAS Catalog REST API v2, trait "lung carcinoma". Keeps single-SNP associations
(one SNP-allele entry, one "chr:pos" location), p <= 5e-8, autosomes, risk (effect) allele
A/C/G/T, one row per rsID with the smallest p-value.
The Catalog is updated continuously, so today's query can include variants added after the
thesis query (October 2026). The thesis list is in expected/thesis_gwascat_lead_snps.tsv;
09_1kg_frequencies.sh analyses both lists.
"""
import json, time, urllib.request
import pandas as pd

base = "https://www.ebi.ac.uk/gwas/rest/api/v2/associations?efo_trait=lung%20carcinoma&size=200&page="
rows, page, n_records = [], 0, 0
while True:
    d = json.load(urllib.request.urlopen(base + str(page), timeout=180))
    recs = d.get("_embedded", {}).get("associations", [])
    n_records += len(recs)
    for r in recs:
        sa, loc = r.get("snp_allele") or [], r.get("locations") or []
        if len(sa) != 1 or len(loc) != 1 or ":" not in loc[0]:
            continue
        chrom, pos = loc[0].split(":", 1)
        rows.append({"rsid": sa[0].get("rs_id"), "risk_allele": sa[0].get("effect_allele"), "chrom": chrom,
                     "pos": pos, "p": r.get("p_value"), "study": r.get("accession_id"), "pmid": r.get("pubmed_id")})
    total = d["page"]["totalPages"]
    print(f"page {page + 1}/{total}: {len(recs)} records")
    page += 1
    if page >= total:
        break
    time.sleep(0.5)

df = pd.DataFrame(rows)
print(f"Records: {n_records} | single-SNP associations: {len(df)}")
df["p"] = pd.to_numeric(df.p, errors="coerce")
df = df[(df.p <= 5e-8) & df.chrom.isin([str(i) for i in range(1, 23)]) & df.risk_allele.isin(list("ACGT"))].copy()
df["chrom"], df["pos"] = df.chrom.astype(int), df.pos.astype(int)
lead = df.sort_values("p", kind="stable").drop_duplicates("rsid").sort_values(["chrom", "pos"], kind="stable")
lead.to_csv("results/gwascat_lung_lead_snps.tsv", sep="\t", index=False)
print(f"Genome-wide significant unique variants today: {len(lead)} from {lead.study.nunique()} studies")

th = pd.read_csv("expected/thesis_gwascat_lead_snps.tsv", sep="\t")
new, gone = sorted(set(lead.rsid) - set(th.rsid)), sorted(set(th.rsid) - set(lead.rsid))
print(f"Thesis list: {len(th)} variants from {th.study.nunique()} studies | added since: {len(new)} | no longer returned: {len(gone)}")
pd.DataFrame({"rsid": new + gone, "change": ["added since thesis"] * len(new) + ["not returned today"] * len(gone)}).to_csv(
    "results/gwascat_changes_since_thesis.tsv", sep="\t", index=False)
