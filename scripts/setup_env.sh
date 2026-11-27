#!/usr/bin/env bash
# One-time setup on a fresh server, from a clone of this repository:
#
#   git clone <repo> && cd <repo> && git checkout gvcal-toolkit
#   scripts/setup_env.sh                 # ~5 min: Miniforge (if absent) + the gvcal env + tests
#
# Installs Miniforge into ~/miniforge3 only if no conda/mamba is found, without touching shell
# startup files. Then creates (or updates) the `gvcal` env from environment-gvcal.yml, installs
# this package into it, runs the test suite on the synthetic fixture and `gvcal validate`.
# Needs network access for the install only; gvcal itself never touches the network.
set -euo pipefail
cd "$(dirname "$0")/.."

if command -v mamba >/dev/null 2>&1; then
  CONDA=mamba
elif command -v conda >/dev/null 2>&1; then
  CONDA=conda
elif [[ -x "$HOME/miniforge3/bin/mamba" ]]; then
  CONDA="$HOME/miniforge3/bin/mamba"
else
  echo "Installing Miniforge into ~/miniforge3"
  curl -fsSL -o /tmp/Miniforge3.sh "https://github.com/conda-forge/miniforge/releases/latest/download/Miniforge3-$(uname)-$(uname -m).sh"
  bash /tmp/Miniforge3.sh -b -p "$HOME/miniforge3"
  rm -f /tmp/Miniforge3.sh
  CONDA="$HOME/miniforge3/bin/mamba"
fi

ENV_PREFIX="$($CONDA env list | awk '$1 == "gvcal" {print $NF}')"
if [[ -n "$ENV_PREFIX" ]]; then
  $CONDA env update -q -n gvcal -f environment-gvcal.yml --prune
else
  $CONDA env create -q -f environment-gvcal.yml
fi
ENV_PREFIX="$($CONDA env list | awk '$1 == "gvcal" {print $NF}')"
export PATH="$ENV_PREFIX/bin:$PATH"

python -m pip install -q -e . --no-deps
gvcal --version
bcftools --version | head -1
python -m pytest -q
gvcal validate

[[ -f config/local.yaml ]] || cp config/example-local.yaml config/local.yaml
cat <<EOF

Setup done. Next:
  export PATH="$ENV_PREFIX/bin:\$PATH"
  \$EDITOR config/local.yaml                 # check every path for this server
  gvcal doctor --config config/local.yaml    # must show no red rows for the census to run
  scripts/run_full.sh config/local.yaml --chr22     # ~10 min timing run
  nohup scripts/run_full.sh config/local.yaml > gvcal_full.log 2>&1 &   # ~3.5 h
EOF
