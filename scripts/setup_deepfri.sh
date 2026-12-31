#!/usr/bin/env bash
# DeepFRI (sequence-only mode): repository, conda environment (Python 3.7, TensorFlow 2.3)
# and the pretrained models (~1 GB). Run on Linux / WSL. Tools go to $PFP_TOOLS
# (default ~/pfp-tools). Safe to re-run: the model archive download resumes and is
# integrity-checked before extraction.
set -euo pipefail
TOOLS="${PFP_TOOLS:-$HOME/pfp-tools}"
CONDA="${CONDA_EXE:-$HOME/miniconda3/bin/conda}"
ENV="$TOOLS/envs/deepfri"
SRC="$TOOLS/deepfri"
MODELS_URL="https://users.flatironinstitute.org/~renfrew/DeepFRI_data/newest_trained_models.tar.gz"
mkdir -p "$TOOLS"

[[ -d "$SRC/.git" || -f "$SRC/predict.py" ]] || git clone https://github.com/flatironinstitute/DeepFRI.git "$SRC"
if [[ ! -x "$ENV/bin/python" ]]; then
  "$CONDA" create -y -q -p "$ENV" -c conda-forge --override-channels python=3.7
fi
if ! "$ENV/bin/python" -c "import deepfrier" 2>/dev/null; then
  "$ENV/bin/pip" install -q "tensorflow==2.3.1" "h5py<3" && (cd "$SRC" && "$ENV/bin/pip" install -q -e .)
fi

cd "$SRC"
if [[ ! -f trained_models/model_config.json ]]; then
  wget -c --tries=20 --progress=dot:giga "$MODELS_URL"
  # The archive has zero padding after the gzip stream: gzip then exits with 2
  # ("trailing garbage ignored", a warning). 1 would mean corrupt data.
  { gzip -dc newest_trained_models.tar.gz || [[ $? -eq 2 ]]; } | tar -x
fi
ls -lh trained_models
