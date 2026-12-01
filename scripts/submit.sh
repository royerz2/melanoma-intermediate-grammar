#!/bin/bash
# Submit a job script with cluster/partition/account taken from config/vsc.env.
# Usage: scripts/submit.sh slurm/10_fig1.slurm [extra sbatch args]
#        RESERVE=1 scripts/submit.sh ...   adds the course CPU reservation
#        GPU=1 ...                         uses GPU_PARTITION / RESERVATION_GPU
set -euo pipefail
cd "$(git rev-parse --show-toplevel)"
[[ -f config/vsc.env ]] || { echo "config/vsc.env missing: copy config/vsc.env.example and fill it" >&2; exit 1; }
# shellcheck disable=SC1091
source config/vsc.env
for v in CLUSTER CPU_PARTITION ACCOUNT; do
  [[ "${!v}" != CHANGE_ME && -n "${!v}" ]] || { echo "set $v in config/vsc.env" >&2; exit 1; }
done
job="$1"; shift
part="$CPU_PARTITION"; resv="$RESERVATION_CPU"
if [[ "${GPU:-0}" == 1 ]]; then part="$GPU_PARTITION"; resv="$RESERVATION_GPU"; fi
args=(--clusters="$CLUSTER" --partition="$part" --account="$ACCOUNT" --export=ALL,CONDA_BASE="$CONDA_BASE")
[[ "${RESERVE:-0}" == 1 ]] && args+=(--reservation="$resv")
mkdir -p logs
echo "sbatch ${args[*]} $* $job"
sbatch "${args[@]}" "$@" "$job"
