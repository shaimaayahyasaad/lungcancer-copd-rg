# Independent re-run (December 2026)

A fresh pipeline, written separately from the scripts in `scripts/`, that rebuilds every analysis from the raw public
data with the same tools and versions (LDSC CBIIT Python 3 port, Genomic SEM 0.0.5, bcftools, PLINK 2, ADMIXTURE 1.3.0)
and compares each number with the values committed in `results/`.
It was run on a SLURM HPC cluster (UNESCO VERLAB).

## Status

| Step | Script | Result |
|---|---|---|
| 01 Downloads and data checks | `scripts/01_download.sh` | Matches: FinnGen variant counts, GSCAN, Pan-UKB, GWAS Catalog (630 → 552 → 156 variants, 24 studies), 1000 Genomes panel |
| 02 Munging | `scripts/02_munge.sh` | Identical for all six GWAS (`../results/rerun/munge_rerun_vs_thesis.tsv`) |
| 02b, 02d GWAS signals (new) | `scripts/02b_gwaslab_mqq.py`, `scripts/02d_gwaslab_publication.py` | `../results/rerun/gwaslab_summary.tsv`, `../results/rerun/gwaslab_leads/` |
| 03 Harmonisation | `scripts/03_harmonise.py` | To run |
| 04–06 Heritability, rg, Genomic SEM | `scripts/04_*`, `05_*`, `06_*` | To run |
| 07–09 Pan-UKB, GWAS Catalog, 1000 Genomes frequencies | `scripts/07_*`, `08_*`, `09*` | Part B code reproduces `results/partb_risk_allele_freq.tsv` exactly |
| 10–12 PCA and ADMIXTURE | `scripts/10_*`, `11_*`, `12_*` | To run |
| 13 Comparison with committed values | `scripts/13_compare_with_thesis.py` | Uses `expected/thesis_values.csv` (589 values) |

## Run

```bash
cd reproducibility
tmux new -s rerun                 # survives a dropped connection
bash setup_envs.sh                # conda envs ldsc_rerun, gsem_rerun, popgen_rerun (once)
bash scripts/01_download.sh       # then each step in turn, e.g.
bash scripts/02_munge.sh 2>&1 | tee logs/step02.log
python scripts/03_harmonise.py 2>&1 | tee logs/step03.log
# ... or all steps:  bash run_all.sh
```

Steps that need internet (01, 08, 09, 10, and the first GWASLab reference download) should run on a login node.
Long steps can go to SLURM, for example:

```bash
sbatch --mem=64G --cpus-per-task=4 --time=04:00:00 --output=logs/step02d.log \
  --wrap="conda activate gwaslab_rerun; python scripts/02d_gwaslab_publication.py"
```

## GWAS signals (GWASLab 4.2.3)

`02b_gwaslab_mqq.py` loads the raw summary statistics with GWASLab, runs `basic_check()` (default settings: variants flagged,
none removed), finds lead variants (p < 5 × 10⁻⁸, 500 kb windows), computes λGC and draws Manhattan/QQ plots.
`02d_gwaslab_publication.py` adds nearest-gene labels, MAF-stratified QQ plots and regional plots of 15q25
(chr15:78.34–78.84 Mb, GRCh38) with LD from 1000 Genomes European samples (`gl.download_ref("1kg_eur_hg38")`).
FinnGen DF13 and GSCAN 2022 positions are both GRCh38.

| GWAS | Variants | λGC | p < 5 × 10⁻⁸ | Lead loci | Top lead |
|---|---|---|---|---|---|
| Lung cancer | 21,325,087 | 1.086 | 766 | 10 | rs12914385 (15q25) |
| NSCLC | 21,325,006 | 1.073 | 629 | 6 | rs12914385 (15q25) |
| COPD | 21,326,060 | 1.176 | 2,478 | 33 | rs16969968 (15q25) |
| Smoking dependency | 21,327,005 | 1.053 | 76 | 1 | rs7180002 (15q25) |
| Smoking initiation | 13,595,219 | 1.483 | 27,974 | 335 | rs7127712 (chr11) |
| Cigarettes per day | 13,763,312 | 1.232 | 4,687 | 54 | rs55853698 (15q25) |

## Figures

`figure_scripts/` contains the scripts for the Methods and appendix figures in `../fig/thesis/`
(analysis pipeline, the 12 munging steps, munging summary, LDSC intercepts and mean χ², PCA variance).
Run them from the repository root.

`word_tables/` builds the thesis appendix (Figures A1–A8, Tables A1–A10) as a Word file; see `word_tables/README.md`.
