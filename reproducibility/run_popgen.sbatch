#!/usr/bin/env bash
# Optional: run the long population-structure steps (10-12) as a SLURM job.
# Only if compute nodes have internet access (step 10 streams 1000 Genomes over https);
# otherwise run  bash run_all.sh 10  in tmux on the login node.
#   sbatch run_popgen.sbatch
#SBATCH --job-name=thesis_popgen
#SBATCH --output=logs/popgen_%j.out
#SBATCH --error=logs/popgen_%j.err
#SBATCH --time=24:00:00
#SBATCH --cpus-per-task=2
#SBATCH --mem=16G
set -euo pipefail
cd "$SLURM_SUBMIT_DIR"
bash run_all.sh 10
