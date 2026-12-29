#!/usr/bin/env bash
# =============================================================================
# setup_envs.sh - run once, on the login node (needs internet).
# Creates three conda environments with the software versions used in the thesis
# and downloads LDSC (Python 3 port, CBIIT/ldsc).
#   ldsc_rerun   : Python 3.11, numpy 1.26.4, pandas 2.3.3, scipy 1.14.1 (LDSC, analysis scripts)
#   gsem_rerun   : R 4.3, lavaan 0.6-19, Genomic SEM 0.0.5 (from GitHub)
#   popgen_rerun : bcftools, plink2, ADMIXTURE 1.3.0
# =============================================================================
set -euo pipefail
source "$(dirname "$0")/config.sh"
eval "$(conda shell.bash hook)"
SOLVER=conda; command -v mamba >/dev/null && SOLVER=mamba

have_env() { conda env list | awk '{print $1}' | grep -qx "$1"; }

if ! have_env "$ENV_LDSC"; then
  log "creating $ENV_LDSC"
  $SOLVER create -y -n "$ENV_LDSC" -c conda-forge --override-channels python=3.11 pip
  conda activate "$ENV_LDSC"
  pip install numpy==1.26.4 pandas==2.3.3 scipy==1.14.1 bitarray==3.11.0 matplotlib==3.9.2
  conda deactivate
fi

if ! have_env "$ENV_GSEM"; then
  log "creating $ENV_GSEM"
  $SOLVER create -y -n "$ENV_GSEM" -c conda-forge --override-channels \
    r-base=4.3 r-lavaan=0.6_19 r-remotes r-data.table r-matrix r-gdata r-stringr r-r.utils \
    r-plyr r-dplyr r-readr r-e1071 r-doparallel r-foreach r-iterators r-rcpp
  conda activate "$ENV_GSEM"
  Rscript -e 'options(repos = "https://cloud.r-project.org"); remotes::install_github("GenomicSEM/GenomicSEM", upgrade = "never"); cat("GenomicSEM", as.character(packageVersion("GenomicSEM")), "| lavaan", as.character(packageVersion("lavaan")), "\n")'
  conda deactivate
fi

if ! have_env "$ENV_POPGEN"; then
  log "creating $ENV_POPGEN"
  $SOLVER create -y -n "$ENV_POPGEN" -c conda-forge -c bioconda bcftools htslib plink2 admixture=1.3.0
fi

[ -d tools/ldsc ] || git clone https://github.com/CBIIT/ldsc.git tools/ldsc

# Record versions
{
  echo "== $(date)"; conda activate "$ENV_LDSC"; python -c "import sys,numpy,pandas,scipy; print('python', sys.version.split()[0], '| numpy', numpy.__version__, '| pandas', pandas.__version__, '| scipy', scipy.__version__)"
  echo "ldsc commit: $(git -C tools/ldsc rev-parse --short HEAD)"
  conda activate "$ENV_GSEM"; Rscript -e 'cat(R.version.string, "| GenomicSEM", as.character(packageVersion("GenomicSEM")), "| lavaan", as.character(packageVersion("lavaan")), "\n")'
  conda activate "$ENV_POPGEN"; bcftools --version | head -1; plink2 --version; admixture --help 2>&1 | grep -m1 Version || true
} | tee logs/software_versions.txt
log "Environments ready."
