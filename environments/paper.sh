#!/usr/bin/env bash
# environments/paper.sh
# Isolated Word-document dependencies, separate from all analytical environments.
set -euo pipefail
source "$(dirname "$0")/../code/activate.sh"
lib="$WORK/environments/paper-docs"
if [[ -d "$lib" ]]; then echo "Use a fresh target $lib" >&2; exit 1; fi
"$PY" -m pip install --disable-pip-version-check --only-binary=:all: --target "$lib" python-docx==1.2.0 lxml==6.2.1 typing_extensions==4.16.0
PYTHONPATH="$lib" "$PY" -B -c 'import docx, lxml; print(docx.__version__, lxml.__version__)'
"$PY" -m pip list --path "$lib" --format=freeze
