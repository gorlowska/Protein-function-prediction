#!/usr/bin/env bash
# Predict GO terms (MF, BP, CC) with DeepGO-SE (ESM2 3B embeddings + ensemble of
# DeepGOZero models) and convert the scores to output/<name>_test.csv.
#   bash scripts/run_deepgose.sh [FASTA] [NAME]
# DEVICE=cuda:0 runs on a GPU (ESM2 3B needs ~12 GB of VRAM in fp32); default cpu.
# Needs ~23 GB of RAM while the ESM2 model loads (see ~/.wslconfig on WSL).
set -euo pipefail
REPO="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
TOOLS="${PFP_TOOLS:-$HOME/pfp-tools}"
FASTA="$(realpath "${1:-$REPO/data/processed/splits/test.fasta}")"
NAME="${2:-deepgose}"
OUT="$TOOLS/runs/$NAME"
mkdir -p "$OUT"

# predict.py writes <input>_esm.pkl (cached embeddings, reused on re-runs) and
# <input>_preds_<ont>.tsv.gz next to its input, so it gets a copy inside the run dir.
cp "$FASTA" "$OUT/$NAME.fa"
cd "$TOOLS/deepgo2"   # predict.py imports the local `deepgo` package
# Threshold 0.01 instead of the default 0.1 so the precision-recall curves cover low scores.
"$TOOLS/envs/deepgose/bin/python" predict.py -if "$OUT/$NAME.fa" -dr "$TOOLS/deepgo2/data" \
  -t 0.01 -d "${DEVICE:-cpu}"

python3 "$REPO/src/pfp/external.py" deepgose --in "$OUT/$NAME" \
  --out "$REPO/output/${NAME}_test.csv"
