#!/usr/bin/env bash
# Annotate a protein FASTA with eggNOG-mapper (DIAMOND mode) and convert the GO terms
# to output/eggnog_<name>.csv.
#   bash scripts/run_eggnog.sh [FASTA] [NAME] [extra emapper options...]
# Example (benchmark without hits to our own species, against annotation leakage):
#   bash scripts/run_eggnog.sh data/processed/splits/test.fasta eggnog_excl \
#        --excluded_taxa 4932,5476,5480
set -euo pipefail
REPO="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
TOOLS="${PFP_TOOLS:-$HOME/pfp-tools}"
FASTA="${1:-$REPO/data/processed/splits/test.fasta}"
NAME="${2:-eggnog}"
shift $(( $# > 2 ? 2 : $# ))
OUT="$TOOLS/runs/$NAME"
mkdir -p "$OUT"
export PATH="$TOOLS/envs/eggnog/bin:$PATH"

# emapper_patched.py = emapper.py with --excluded_taxa also excluding the given species itself.
"$TOOLS/envs/eggnog/bin/python" "$REPO/scripts/emapper_patched.py" -i "$FASTA" --itype proteins -m diamond --data_dir "$TOOLS/eggnog-data" \
  --go_evidence non-electronic --cpu "${CPU:-8}" --override \
  -o "$NAME" --output_dir "$OUT" --temp_dir "$OUT" "$@"

python3 "$REPO/src/pfp/external.py" eggnog --in "$OUT/$NAME.emapper.annotations" \
  --out "$REPO/output/${NAME}_test.csv"
