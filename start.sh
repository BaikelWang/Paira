#!/usr/bin/env bash
set -euo pipefail
umask 077
cd -- "$(dirname -- "$0")"
python_bin="${PAIRA_PYTHON:-.venv/bin/python}"
if [[ ! -x "$python_bin" ]]; then
    echo "Create the Python 3.12 environment described in README.md or set PAIRA_PYTHON." >&2
    exit 2
fi
export PYTHONNOUSERSITE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MPLBACKEND=Agg
exec "$python_bin" -m pdfapp "$@"
