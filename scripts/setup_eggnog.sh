#!/usr/bin/env bash
# eggNOG-mapper: conda environment + databases (~50 GB: annotations ~40 GB, DIAMOND ~9 GB).
# Run on Linux / WSL. Tools go to $PFP_TOOLS (default ~/pfp-tools). Safe to re-run.
#
# The databases are fetched with wget directly instead of download_eggnog_data.py:
# that script still points at eggnogdb.embl.de, which no longer resolves, and it
# reports "Finished" even when every download failed (leaving empty .gz files).
set -euo pipefail
TOOLS="${PFP_TOOLS:-$HOME/pfp-tools}"
CONDA="${CONDA_EXE:-$HOME/miniconda3/bin/conda}"
ENV="$TOOLS/envs/eggnog"
DATA="$TOOLS/eggnog-data"
BASE_URL="${EGGNOG_URL:-http://eggnog5.embl.de/download/emapperdb-5.0.2}"
mkdir -p "$TOOLS" "$DATA"

if [[ ! -x "$ENV/bin/emapper.py" ]]; then
  "$CONDA" create -y -q -p "$ENV" -c conda-forge -c bioconda --override-channels python=3.11 eggnog-mapper
fi
export PATH="$ENV/bin:$PATH"
emapper.py --version || true

cd "$DATA"
fetch() {  # fetch <archive>: resumable download; empty leftovers from failed runs are replaced
  [[ -s "$1" ]] || rm -f "$1"
  wget -c --tries=20 --progress=dot:giga "$BASE_URL/$1"
}

if [[ ! -s eggnog.db ]]; then
  fetch eggnog.db.gz && gunzip -f eggnog.db.gz
fi
if [[ ! -s eggnog.taxa.db ]]; then
  fetch eggnog.taxa.tar.gz && tar -zxf eggnog.taxa.tar.gz && rm eggnog.taxa.tar.gz
fi
if [[ ! -s eggnog_proteins.dmnd ]]; then
  fetch eggnog_proteins.dmnd.gz && gunzip -f eggnog_proteins.dmnd.gz
fi
ls -lh "$DATA"
emapper.py --version
