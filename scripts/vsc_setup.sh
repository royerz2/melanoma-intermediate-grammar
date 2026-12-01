#!/bin/bash -l
# One-time VSC setup, safe to re-run (skips what already exists). Run on a login node:
#     bash scripts/vsc_setup.sh 2>&1 | tee logs/vsc_setup.txt
# Installs Miniforge in $VSC_DATA/miniforge3 (home is too small), creates the melgrammar
# environment, registers its Jupyter kernel for Open OnDemand, runs the smoke test and the
# unit tests, and prints the cluster/reservation report used to fill config/vsc.env.
set -euo pipefail
cd "$(git rev-parse --show-toplevel)"
mkdir -p logs
: "${VSC_DATA:?VSC_DATA is not set: run this on a VSC login node}"
CONDA_BASE="$VSC_DATA/miniforge3"

if [[ ! -x "$CONDA_BASE/bin/mamba" ]]; then
  echo "== installing Miniforge into $CONDA_BASE"
  installer="$VSC_DATA/Miniforge3-Linux-x86_64.sh"
  curl -fsSL -o "$installer" https://github.com/conda-forge/miniforge/releases/latest/download/Miniforge3-Linux-x86_64.sh
  bash "$installer" -b -p "$CONDA_BASE"
  rm -f "$installer"
else
  echo "== Miniforge present: $CONDA_BASE"
fi
# shellcheck disable=SC1091
source "$CONDA_BASE/etc/profile.d/conda.sh"

if ! conda env list | awk '{print $1}' | grep -qx melgrammar; then
  echo "== creating environment melgrammar (10-15 min)"
  "$CONDA_BASE/bin/mamba" env create -y -f environment.yml   # mamba is not on PATH after conda.sh
else
  echo "== environment melgrammar present"
fi
conda activate melgrammar

python -m ipykernel install --user --name melgrammar --display-name "melgrammar" >/dev/null
echo "== smoke test"
python -c "import pyBigWig, pybedtools; print('ok')"
echo "fimo $(fimo --version)"
pyGenomeTracks --version
pytest -q

echo "== cluster report (copy CLUSTER / CPU_PARTITION / GPU_PARTITION into config/vsc.env)"
bash scripts/vsc_check.sh
[[ -f config/vsc.env ]] || cp config/vsc.env.example config/vsc.env
echo "== done. Edit config/vsc.env, then follow 'Running on the VSC' in README.md"
