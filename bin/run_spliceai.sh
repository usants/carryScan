#!/usr/bin/env bash
# run_spliceai.sh — optional local SpliceAI scorer for class-4u splice-region variants.
#   --install   create Python 3.11 venv with TensorFlow 2.15 and SpliceAI 1.3 (via uv)
#   (no args)   score newest run's unscored splice-region variants and refresh stage 3 + report
#   --run DIR   same for a specific run folder
set -euo pipefail

ROOT="$(cd "$(dirname "$0")/.." && pwd)"
PY="${PYTHON:-$(command -v python3)}"
cd "$ROOT"
eval "$("$PY" -m carrier.paths --sh)"

if [ "${1:-}" = "--install" ]; then
  if ! command -v uv >/dev/null 2>&1; then
    echo "ERROR: uv not found. Install uv (https://docs.astral.sh/uv/) first."
    exit 1
  fi
  uv python install 3.11
  uv venv --python 3.11 "$CARRYSCAN_SPLICEAI_VENV"
  if [ "$(uname)" = "Darwin" ]; then TF="tensorflow==2.15.1"; else TF="tensorflow-cpu==2.15.1"; fi
  VIRTUAL_ENV="$CARRYSCAN_SPLICEAI_VENV" uv pip install "$TF" "setuptools<81" spliceai
  "$CARRYSCAN_SPLICEAI_VENV/bin/spliceai" -h >/dev/null 2>&1 && echo "SpliceAI installed in $CARRYSCAN_SPLICEAI_VENV" || { echo "SpliceAI install check failed"; exit 1; }
  exit 0
fi

export TF_CPP_MIN_LOG_LEVEL=2 PYTHONWARNINGS=ignore
exec "$PY" -m carrier.spliceai_local "$@"
