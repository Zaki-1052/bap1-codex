#!/usr/bin/env bash
# investigations/polycomb/code/depletion_step.sh
# Single-threaded full-reference stage on the original external depletion samples.
set -euo pipefail
source "$(dirname "$0")/env.sh"
idx=1
while [[ -e $PC/logs/depletion_step_$idx.log ]]; do idx=$((idx+1)); done
file=$PC/logs/depletion_step_$idx.log
if bash "$PC/code/log.sh" "depletion_step_$idx" "$PY" -u "$PC/code/shipman_full.py"; then
    tail -3 "$file"|head -2
else
    status=$?
    tail -15 "$file"
    exit "$status"
fi
