#!/bin/bash -l
# One-time VSC setup, safe to re-run (skips what already exists). Run on a login node,
# detached so a dropped SSH session does not kill it:
#     nohup bash scripts/vsc_setup.sh > logs/vsc_setup.txt 2>&1 &
#     tail -f logs/vsc_setup.txt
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

# Login nodes cap threads per user; mamba's parallel download/extract fails there with
# "Resource temporarily unavailable". conda (libmamba solver) with a small fetch pool does not.
export CONDA_FETCH_THREADS=2 CONDA_VERIFY_THREADS=1 CONDA_EXECUTE_THREADS=1 CONDA_REPODATA_THREADS=2

env_ok() { conda run -n melgrammar python -c "import melgrammar, pyBigWig, pybedtools" >/dev/null 2>&1; }
if env_ok; then
  echo "== environment melgrammar present and importable"
else
  if conda env list | awk '{print $1}' | grep -qx melgrammar; then
    echo "== environment melgrammar exists but is broken (interrupted install): removing"
    conda env remove -y -n melgrammar
  fi
  echo "== creating environment melgrammar (15-30 min with 2 fetch threads)"
  conda env create --yes -f environment.yml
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
