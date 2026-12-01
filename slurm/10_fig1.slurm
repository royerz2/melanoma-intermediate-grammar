#!/bin/bash -l
# Figure 1 (Brief 3): consensus peaks, signal matrix, mixture test. Needs 00_download.
# Submit: scripts/submit.sh slurm/10_fig1.slurm   (no Slurm: CONDA_BASE=~/miniforge3 bash slurm/10_fig1.slurm)
#SBATCH --job-name=10_fig1
#SBATCH --account=lp_edu_comparativegenomics
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --time=02:00:00
#SBATCH --output=logs/%x_%j.out
set -euo pipefail

source "${CONDA_BASE:-$VSC_DATA/miniforge3}/etc/profile.d/conda.sh"
conda activate melgrammar
cd "${SLURM_SUBMIT_DIR:-$(git rev-parse --show-toplevel)}"
echo "host=$(hostname) start=$(date -Is) git=$(git rev-parse --short HEAD) job=${SLURM_JOB_ID:-none}"

python scripts/run_fig1.py --jobs "${SLURM_CPUS_PER_TASK:-8}"

echo "end=$(date -Is)"
