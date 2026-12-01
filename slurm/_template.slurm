#!/bin/bash -l
# Template for every job script in slurm/. Copy, set job name and resources, add the command.
# Cluster, partition, account and (optional) reservation are NOT set here: submit with
#     scripts/submit.sh slurm/<job>.slurm            # normal queue
#     RESERVE=1 scripts/submit.sh slurm/<job>.slurm  # course reservation (8 Dec 14-16h only)
# which reads config/vsc.env. Without Slurm (laptop, rig) the script also runs as
#     CONDA_BASE=~/miniforge3 bash slurm/<job>.slurm
#SBATCH --job-name=CHANGE_ME
#SBATCH --account=lp_edu_comparativegenomics
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=01:00:00
#SBATCH --output=logs/%x_%j.out
set -euo pipefail

source "${CONDA_BASE:-$VSC_DATA/miniforge3}/etc/profile.d/conda.sh"
conda activate melgrammar
cd "${SLURM_SUBMIT_DIR:-$(git rev-parse --show-toplevel)}"
echo "host=$(hostname) start=$(date -Is) git=$(git rev-parse --short HEAD) job=${SLURM_JOB_ID:-none}"

# ... stage command here ...

echo "end=$(date -Is)"
