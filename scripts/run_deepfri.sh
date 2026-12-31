#!/usr/bin/env bash
# Predict GO terms (MF, BP, CC) with DeepFRI in sequence-only mode (CNN on the LSTM
# language-model embeddings; no structures needed) and convert the full score matrix
# to output/<name>_test.csv.
#   bash scripts/run_deepfri.sh [FASTA] [NAME]
set -euo pipefail
REPO="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
TOOLS="${PFP_TOOLS:-$HOME/pfp-tools}"
FASTA="$(realpath "${1:-$REPO/data/processed/splits/test.fasta}")"
NAME="${2:-deepfri}"
OUT="$TOOLS/runs/$NAME"
mkdir -p "$OUT"

# predict.py loads trained_models/ relative to the working directory.
cd "$TOOLS/deepfri"
"$TOOLS/envs/deepfri/bin/python" predict.py --fasta_fn "$FASTA" -ont mf bp cc \
  --model_config trained_models/model_config.json -o "$OUT/$NAME"

python3 "$REPO/src/pfp/external.py" deepfri --in "$OUT/$NAME" --min-score 0.01 \
  --out "$REPO/output/${NAME}_test.csv"
