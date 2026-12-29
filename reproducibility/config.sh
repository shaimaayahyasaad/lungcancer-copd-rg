# =============================================================================
# config.sh - settings for every step. Sourced by each script; nothing to run here.
# =============================================================================
PROJ="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
cd "$PROJ"
THREADS="${THREADS:-2}"                     # thesis ADMIXTURE/plink2 used 2 threads

# Conda environments (created by setup_envs.sh)
ENV_LDSC=ldsc_rerun
ENV_GSEM=gsem_rerun
ENV_POPGEN=popgen_rerun
use_env() { eval "$(conda shell.bash hook)"; conda activate "$1"; }

# LDSC (Python 3 port, CBIIT/ldsc v3.0.2)
LDSC_DIR="$PROJ/tools/ldsc"
export PYTHONPATH="$LDSC_DIR${PYTHONPATH:+:$PYTHONPATH}"

# ---- Data sources ---------------------------------------------------------------
FINNGEN_BASE=https://finngen-public-data-r13.storage.googleapis.com/summary_stats
ENDPOINTS="C3_BRONCHUS_LUNG_WIDE C3_LUNG_NONSMALL_WIDE J10_COPD SMOKING_DEPEND"
PANUKB_LD_BASE=https://pan-ukb-us-east-1.s3.amazonaws.com/ld_release
PANUKB_MANIFEST=https://pan-ukb-us-east-1.s3.amazonaws.com/sumstats_release/phenotype_manifest.tsv.bgz
GSCAN_URL=https://conservancy.umn.edu/server/api/core/bitstreams/4e3247b6-f2b8-4d5b-824e-bb88a8e9978a/content   # DRUM doi:10.13020/przg-dp88
KG_PANEL=http://ftp.1000genomes.ebi.ac.uk/vol1/ftp/release/20130502/integrated_call_samples_v3.20130502.ALL.panel
KG_REL=http://ftp.1000genomes.ebi.ac.uk/vol1/ftp/data_collections/1000_genomes_project/release/20190312_biallelic_SNV_and_INDEL
kg_vcf() { echo "$KG_REL/ALL.chr$1.shapeit2_integrated_snvindels_v2a_27022019.GRCh38.phased.vcf.gz"; }
POPS_AFR="YRI GWD MSL ESN LWK"
POPS_EUR="CEU GBR TSI"

# ---- Paths --------------------------------------------------------------------------
LD="--ref-ld ref/UKBB.EUR.rsid --w-ld ref/UKBB.EUR.rsid"
mkdir -p data/finngen data/gscan data/panukb data/1kg data/popgen ref munged results/popgen/admixture fig logs

log() { echo "[$(date '+%Y-%m-%d %H:%M:%S')] $*"; }
