#!/bin/bash
# investigations/cell_identity/metadata.sh
set -euo pipefail
g++ --version
g++ -Wall -O3 -o "$TMPDIR/aggregate" aggregate.cpp
"$PY" extract.py
