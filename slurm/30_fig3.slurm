#!/bin/bash -l
# Figure 3 (Brief 5): LINC00518 tracks and SOX10-KD quantification. Needs 10_fig1.
# Submit: scripts/submit.sh slurm/30_fig3.slurm   (no Slurm: CONDA_BASE=~/miniforge3 bash slurm/30_fig3.slurm)
#SBATCH --job-name=30_fig3
#SBATCH --account=lp_edu_comparativegenomics
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=00:30:00
#SBATCH --output=logs/%x_%j.out
set -euo pipefail

source "${CONDA_BASE:-$VSC_DATA/miniforge3}/etc/profile.d/conda.sh"
conda activate melgrammar
cd "${SLURM_SUBMIT_DIR:-$(git rev-parse --show-toplevel)}"
echo "host=$(hostname) start=$(date -Is) git=$(git rev-parse --short HEAD) job=${SLURM_JOB_ID:-none}"

python scripts/run_fig3.py --jobs "${SLURM_CPUS_PER_TASK:-4}"

echo "end=$(date -Is)"
