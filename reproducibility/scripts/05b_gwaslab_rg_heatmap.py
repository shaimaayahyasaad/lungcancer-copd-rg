#!/usr/bin/env python
"""05b_gwaslab_rg_heatmap.py - genetic correlation heatmaps with GWASLab (gl.read_ldsc + gl.plot_rg).

  fig/Figure_rg_heatmap_thesis.png/.pdf  the 8 pairs in the thesis (results/rg_*.log)
  fig/Figure_rg_heatmap_all.png/.pdf     all 15 pairs (results/rgall_*.log, from 05c_rg_all_pairs.sh), if present
  results/rg_table_thesis.tsv, results/rg_table_all.tsv
Stars: * p < 0.05, ** FDR < 0.05, *** Bonferroni < 0.05; a filled cell = Bonferroni-significant.
Run from ~/thesis_rerun (env gwaslab_rerun):  python scripts/05b_gwaslab_rg_heatmap.py
"""
import glob, os, re
import gwaslab as gl
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt

LABEL = {"C3_BRONCHUS_LUNG_WIDE": "Lung cancer", "C3_LUNG_NONSMALL_WIDE": "NSCLC", "J10_COPD": "COPD",
         "SMOKING_DEPEND": "Smoking dependency", "GSCAN_SmkInit": "Smoking initiation", "GSCAN_CigDay": "Cigarettes per day"}
ORDER = list(LABEL.values())
os.makedirs("fig", exist_ok=True)


def short(path):
    m = re.search(r"munged/(.+?)\.harm\.sumstats\.gz", str(path))
    return LABEL.get(m.group(1), m.group(1)) if m else str(path)


def heatmap(logs, tag):
    print(f"== {tag}: {len(logs)} log files")
    ldsc = gl.read_ldsc(logs, mode="rg")
    for c in ("p1", "p2"):
        ldsc[c] = ldsc[c].map(short)
    for c in ("rg", "se", "z", "p"):
        if c in ldsc.columns:
            ldsc[c] = ldsc[c].astype(float)
    ldsc = ldsc.drop_duplicates(subset=["p1", "p2"])
    cols = [c for c in ["p1", "p2", "rg", "se", "z", "p", "gcov_int", "gcov_int_se"] if c in ldsc.columns]
    ldsc[cols].to_csv(f"results/rg_table_{tag}.tsv", sep="\t", index=False)
    print(ldsc[cols].to_string(index=False))
    kw = dict(sig_levels=[0.05], corrections=["non", "fdr", "bon"], panno_texts=["*", "**", "***"],
              full_cell=("bon", 0.05), fig_kwargs={"figsize": (8, 8), "dpi": 300},
              save=f"fig/Figure_rg_heatmap_{tag}.png", save_kwargs={"dpi": 300, "bbox_inches": "tight"})
    try:
        gl.plot_rg(ldsc, sort_key=lambda s: s.map({n: i for i, n in enumerate(ORDER)}), **kw)
    except Exception as e:  # sort_key form differs between GWASLab versions
        print(f"   sort_key not accepted ({type(e).__name__}: {e}); plotting in GWASLab's default order")
        gl.plot_rg(ldsc, **kw)
    plt.savefig(f"fig/Figure_rg_heatmap_{tag}.pdf", bbox_inches="tight")
    plt.close("all")
    print(f"   wrote fig/Figure_rg_heatmap_{tag}.png/.pdf")


heatmap(sorted(glob.glob("results/rg_*.log")), "thesis")
allpairs = sorted(glob.glob("results/rgall_*.log"))
if allpairs:
    heatmap(allpairs, "all")
else:
    print("No results/rgall_*.log yet: run scripts/05c_rg_all_pairs.sh for the full 15-pair matrix.")
