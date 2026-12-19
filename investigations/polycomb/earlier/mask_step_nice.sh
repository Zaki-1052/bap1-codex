#!/usr/bin/env bash
# investigations/polycomb/code/mask_step.sh
# One validated step. Run repeatedly only after the reference check, and stop on first nonzero exit.
set -euo pipefail
source "$(dirname "$0")/env.sh"
threads=$1
portion=$2
key=1
while [[ -e "$PC/logs/mask_step_$key.log" ]]; do key=$((key+1)); done
output="$PC/logs/mask_step_$key.log"
[[ -s "$PC/results/mask_h3k27_parser.tsv" && -s "$PC/results/mask_h3k27_indices.tsv" ]]
printf 'stage %s ' "$key"
if bash "$PC/code/log.sh" "mask_step_$key" nice -n 10 "$PY" -u "$PC/code/mask_compare.py" --threads "$threads" --portion "$portion"; then
    tail -3 "$output" | head -2
else
    code=$?
    tail -12 "$output"
    exit "$code"
fi
