#!/usr/bin/env bash
# investigations/polycomb/code/conway_step.sh
set -euo pipefail
source "$(dirname "$0")/env.sh"
n=$1
if [[ $n == 1 || $n == 3 ]]; then
    n=$("$PY" "$PC/code/worker_limit.py")
fi
idx=1
while [[ -e $PC/logs/esc_step_$idx.log ]]; do idx=$((idx+1)); done
file=$PC/logs/esc_step_$idx.log
printf 'stage %s ' "$idx"
if bash "$PC/code/log.sh" "esc_step_$idx" "$PY" -u "$PC/code/conway_align.py" --threads "$n" --portion "$2"; then
    tail -3 "$file" | head -2
else
    exit_code=$?
    tail -12 "$file"
    exit "$exit_code"
fi
