#!/bin/bash -l
# Download all inputs and verify checksums (Brief 2).
# Only useful if compute nodes have outbound internet (check with the srun line printed by
# scripts/vsc_check.sh). If they do not, run on the login node instead:
#     nice -n 19 python scripts/download.py
#SBATCH --job-name=00_download
#SBATCH --account=lp_edu_comparativegenomics
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=02:00:00
#SBATCH --output=logs/%x_%j.out
set -euo pipefail

source "${CONDA_BASE:-$VSC_DATA/miniforge3}/etc/profile.d/conda.sh"
conda activate melgrammar
cd "${SLURM_SUBMIT_DIR:-$(git rev-parse --show-toplevel)}"
echo "host=$(hostname) start=$(date -Is) git=$(git rev-parse --short HEAD) job=${SLURM_JOB_ID:-none}"

python scripts/download.py --jobs 2
python scripts/download.py --only extra     # optional GSE134432 RNA-seq table (Figure 3 panel D)
python scripts/inspect_inputs.py | tee results/inputs_inspection.txt

echo "end=$(date -Is)"
