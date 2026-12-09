#!/usr/bin/env bash
# Protein function prediction dashboard (Linux / macOS):  bash run_app.sh
# First run creates .venv-app and installs app/requirements.txt (a few minutes); later runs start at once.
set -euo pipefail
cd "$(dirname "${BASH_SOURCE[0]}")"
URL="http://127.0.0.1:8501"

if [[ ! -x .venv-app/bin/python ]]; then
  echo "Creating the app environment in .venv-app ..."
  "${PYTHON:-python3}" -m venv .venv-app || {
    echo "Python 3.10+ with venv support is required (Debian/Ubuntu: sudo apt install python3-venv)." >&2
    rm -rf .venv-app; exit 1; }
fi
echo "Checking packages ..."
.venv-app/bin/python -m pip install -q --disable-pip-version-check -r app/requirements.txt

# Open the browser once the server is up (no-op where no opener exists).
( sleep 5; for opener in xdg-open open wslview; do command -v "$opener" >/dev/null && { "$opener" "$URL"; break; }; done ) \
  >/dev/null 2>&1 &
echo "The app runs at $URL  -  press Ctrl+C to stop it."
exec .venv-app/bin/python -m streamlit run app/Home.py
