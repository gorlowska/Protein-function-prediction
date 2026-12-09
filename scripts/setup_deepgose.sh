#!/usr/bin/env bash
# DeepGO-SE: repository, conda environment (Python 3.10, PyTorch 2.0 + DGL, pinned by the
# authors' requirements.txt), the pretrained models / GO files (data.tar.gz, ~15 GB) and the
# ESM2 3B weights (~5.7 GB download, ~11 GB in memory). Run on Linux / WSL. Tools go to
# $PFP_TOOLS (default ~/pfp-tools). Safe to re-run: downloads resume.
set -euo pipefail
TOOLS="${PFP_TOOLS:-$HOME/pfp-tools}"
CONDA="${CONDA_EXE:-$HOME/miniconda3/bin/conda}"
ENV="$TOOLS/envs/deepgose"
SRC="$TOOLS/deepgo2"
DATA_URL="https://bio2vec.net/data/deepgo/deepgo2/data.tar.gz"
ESM_URL="https://dl.fbaipublicfiles.com/fair-esm/models/esm2_t36_3B_UR50D.pt"
ESM_REG_URL="https://dl.fbaipublicfiles.com/fair-esm/regression/esm2_t36_3B_UR50D-contact-regression.pt"
mkdir -p "$TOOLS"

[[ -f "$SRC/predict.py" ]] || git clone https://github.com/bio-ontology-research-group/deepgo2.git "$SRC"
if [[ ! -x "$ENV/bin/python" ]]; then
  "$CONDA" create -y -q -p "$ENV" -c conda-forge --override-channels python=3.10
fi
if ! "$ENV/bin/python" -c "import esm, dgl, torch" 2>/dev/null; then
  # requirements.txt pins dgl==1.1.2+cu117 from data.dgl.ai, which is unreachable; the CPU
  # build of the same version from PyPI is enough (prediction only imports dgl).
  grep -v '^dgl==' "$SRC/requirements.txt" > "$ENV/requirements.txt"
  "$ENV/bin/pip" install -q -r "$ENV/requirements.txt" "dgl==1.1.2"
fi

# ESM2 weights go to the torch hub cache, where fair-esm looks for them.
HUB="${TORCH_HOME:-$HOME/.cache/torch}/hub/checkpoints"
mkdir -p "$HUB"
(cd "$HUB" && wget -c -q "$ESM_URL" && wget -c -q "$ESM_REG_URL")

cd "$SRC"
if [[ ! -f data/go.obo ]]; then
  wget -c --tries=20 --progress=dot:giga "$DATA_URL"
  tar -xzf data.tar.gz && rm data.tar.gz
fi
ls -lh data data/mf
