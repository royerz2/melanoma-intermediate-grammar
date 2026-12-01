#!/bin/bash -l
# Figure 2 (Brief 4): one FIMO scan of all consensus peaks, then region sets, 10 leave-one-line-out folds and statistics. Needs 10_fig1. One job instead of the brief's --array=0-9: every fold is a lookup into the same scan.
# Submit: scripts/submit.sh slurm/20_fig2.slurm   (no Slurm: CONDA_BASE=~/miniforge3 bash slurm/20_fig2.slurm)
#SBATCH --job-name=20_fig2
#SBATCH --account=lp_edu_comparativegenomics
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --time=04:00:00
#SBATCH --output=logs/%x_%j.out
set -euo pipefail

source "${CONDA_BASE:-$VSC_DATA/miniforge3}/etc/profile.d/conda.sh"
conda activate melgrammar
cd "${SLURM_SUBMIT_DIR:-$(git rev-parse --show-toplevel)}"
echo "host=$(hostname) start=$(date -Is) git=$(git rev-parse --short HEAD) job=${SLURM_JOB_ID:-none}"

python scripts/run_fig2.py --jobs "${SLURM_CPUS_PER_TASK:-8}"

echo "end=$(date -Is)"
