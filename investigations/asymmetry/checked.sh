#!/usr/bin/env bash
# investigations/asymmetry/checked.sh
# Use a fresh log prefix for a rerun. Run from workspace root after variant/identity.py.
set -euo pipefail
source research/code/activate.sh
s=research/investigations/asymmetry
label=$1
shift
for step in "$@"
do
    echo "$(date -u +%FT%TZ) $step"
    sha256sum "$s"/{extract,effects,direction,paired_grid}.py
    bash research/code/logrun.sh "${label}_$step" "$PY" -u "$s/$step.py"
    echo "$(date -u +%FT%TZ) verified exit 0 $step"
done
