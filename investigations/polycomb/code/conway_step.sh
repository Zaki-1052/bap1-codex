#!/usr/bin/env bash
# investigations/polycomb/code/conway_step.sh
set -euo pipefail
source "$(dirname "$0")/env.sh"
n=$1
# Stop the original pilot after two verified libraries. The complete ESC experiment
# requires the independently verified standard mouse index, never a mixture of indices.
if [[ -s "$PCWORK/conway/read_meta/SRR13204623_complete.json" && -s "$PCWORK/conway/read_meta/SRR14552224_complete.json" ]]; then
    printf 'finished masked two-sample comparison, pending full index\n'
    exit 0
fi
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
