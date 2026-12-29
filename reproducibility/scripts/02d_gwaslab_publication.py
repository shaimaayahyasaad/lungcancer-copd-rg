#!/usr/bin/env python3
"""
02d_gwaslab_publication.py - publication-style GWASLab plots, like the GWASLab documentation examples:

  A. Manhattan + MAF-stratified QQ with nearest-gene labels (anno="GENENAME"),
     y-axis break above 20, the 15q25 lead highlighted (red) and rs16969968 pinpointed.
  B. Regional plot of 15q25 (CHRNA5-A3-B4) coloured by LD r2 with the lead variant
     (1000 Genomes EUR, GRCh38), with recombination rate and gene track.

Run 02b_gwaslab_mqq.py first (this script reads its lead-variant files).

ONE-TIME SETUP on the LOGIN node (needs internet; compute nodes may not have it):
    conda activate gwaslab_rerun
    python -c "import gwaslab as gl; gl.download_ref('1kg_eur_hg38'); print(gl.get_path('1kg_eur_hg38'))"
    conda install -c bioconda tabix -y          # makes regional plots much faster (optional)

RUN (compute node):
    sbatch --job-name=gl_pub --mem=64G --cpus-per-task=4 --time=04:00:00 --output=logs/step02d.log \
      --wrap="source ~/.bashrc; conda activate gwaslab_rerun; cd ~/thesis_rerun; python scripts/02d_gwaslab_publication.py"
    # one GWAS only:  ... python scripts/02d_gwaslab_publication.py J10_COPD

Outputs: fig/gwaslab_pub/mqq_<trait>.png   and   fig/gwaslab_pub/region15q25_<trait>.png
"""
import os, sys, traceback
import pandas as pd
import gwaslab as gl

os.chdir(os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
os.makedirs("fig/gwaslab_pub", exist_ok=True)
THREADS = int(os.environ.get("SLURM_CPUS_PER_TASK", 2))
SIG = 5e-8
COLORS = ["#1F6FA8", "#7FB8D6"]                       # two blues, as in the GWASLab example
REGION = (15, 78_340_583, 78_840_583)                  # 500 kb either side of rs16969968 (GRCh38)
PIN = ["rs16969968"]                                   # CHRNA5 missense variant (thesis Part B)

FINNGEN = dict(rsid="rsids", chrom="#chrom", pos="pos", ea="alt", nea="ref",
               eaf="af_alt", beta="beta", se="sebeta", p="pval", build="38")
GSCAN = dict(rsid="RSID", chrom="CHR", pos="POS", ea="EFFECT_ALLELE", nea="OTHER_ALLELE",
             eaf="AF_1000G", beta="BETA", se="SE", p="P", n="N", build="38")
GWAS = {
    "C3_BRONCHUS_LUNG_WIDE": ("Lung cancer (FinnGen DF13)", "data/finngen/finngen_R13_C3_BRONCHUS_LUNG_WIDE.gz", FINNGEN),
    "C3_LUNG_NONSMALL_WIDE": ("Non-small cell lung cancer (FinnGen DF13)", "data/finngen/finngen_R13_C3_LUNG_NONSMALL_WIDE.gz", FINNGEN),
    "J10_COPD":              ("COPD (FinnGen DF13)", "data/finngen/finngen_R13_J10_COPD.gz", FINNGEN),
    "SMOKING_DEPEND":        ("Smoking dependency (FinnGen DF13)", "data/finngen/finngen_R13_SMOKING_DEPEND.gz", FINNGEN),
    "GSCAN_SmkInit":         ("Smoking initiation (GSCAN 2022, EUR)", "data/gscan/GSCAN_SmkInit_2022_GWAS_SUMMARY_STATS_EUR.txt.gz", GSCAN),
    "GSCAN_CigDay":          ("Cigarettes per day (GSCAN 2022, EUR)", "data/gscan/GSCAN_CigDay_2022_GWAS_SUMMARY_STATS_EUR.txt.gz", GSCAN),
}

try:
    VCF = gl.get_path("1kg_eur_hg38")
except Exception:
    VCF = None
if not VCF or not os.path.exists(str(VCF)):
    print("WARNING: 1kg_eur_hg38 not found - regional plots will have no LD colours. "
          "Run the one-time setup line on the login node.")
    VCF = None
print(f"GWASLab {getattr(gl, '__version__', '?')} | LD reference: {VCF}")

for t in (sys.argv[1:] or list(GWAS)):
    title, path, cols = GWAS[t]
    print(f"\n===== {t} =====", flush=True)
    ss = gl.Sumstats(path, sep="\t", verbose=True, **cols)
    ss.basic_check(threads=THREADS)

    # 15q25 lead(s) of this GWAS, from 02b, to highlight in red
    lead = pd.read_csv(f"results/gwaslab/lead_{t}.tsv", sep="\t")
    hl = lead[(lead.CHR.astype(str) == "15") & lead.POS.between(REGION[1], REGION[2])
              & lead.rsID.astype(str).str.startswith("rs")].rsID.tolist()
    print(f"  highlight (15q25 lead): {hl}")
    # label only the strongest lead loci (default 12) so gene names do not overlap
    NLAB = int(os.environ.get("NLAB", 12))
    top = lead[lead.rsID.astype(str).str.startswith("rs")].sort_values("P").head(NLAB).rsID.tolist()

    common = dict(mode="mqq", skip=2, cut=20, sig_level=SIG, colors=COLORS, title=title,
                  highlight=hl or None, highlight_windowkb=500, pinpoint=PIN, pinpoint_color="green",
                  stratified=True, build="38", anno_style="right", windowsizekb=500, anno_set=top,
                  fig_kwargs={"figsize": (15, 5), "dpi": 300}, save_kwargs={"dpi": 600},
                  save=f"fig/gwaslab_pub/mqq_{t}.png")
    # A. Manhattan + stratified QQ, gene names; fall back to rsIDs if gene annotation is unavailable
    try:
        ss.plot_mqq(anno="GENENAME", **common)
    except Exception:
        traceback.print_exc()
        print("  GENENAME annotation failed - falling back to rsID labels")
        ss.plot_mqq(anno="rsID", **common)

    # B. Regional plot of 15q25 coloured by LD with the lead variant
    try:
        ss.plot_mqq(mode="r", region=REGION, vcf_path=VCF, build="38", region_grid=True,
                    anno="rsID", title=f"{title}: 15q25", sig_level=SIG,
                    fig_kwargs={"figsize": (14, 8), "dpi": 300}, save_kwargs={"dpi": 600},
                    save=f"fig/gwaslab_pub/region15q25_{t}.png")
    except Exception:
        traceback.print_exc()
        print("  regional plot failed for", t)
    ss.log.save(f"logs/gwaslab_pub_{t}.log")
    del ss
print("\nDone. Plots in fig/gwaslab_pub/")
