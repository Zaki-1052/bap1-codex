#!/usr/bin/env bash
# investigations/polycomb/code/parmar_step.sh
set -euo pipefail
source "$(dirname "$0")/env.sh"
assigned=$1
# During a lengthy supplementary matching computation, share one of the three
# CPUs with the simultaneous verification task. Existing alignment records
# include exact offsets and counts and do not depend on the next worker limit.
if [[ $assigned == 3 && -f "$TMPDIR/share_parmar_cpu" ]]; then assigned=2; fi
idx=1
while [[ -e $PC/logs/parmar_step_$idx.log ]]; do idx=$((idx+1)); done
file=$PC/logs/parmar_step_$idx.log
printf 'stage %s ' "$idx"
if bash "$PC/code/log.sh" "parmar_step_$idx" "$PY" -u "$PC/code/parmar_align.py" --threads "$assigned"; then
    tail -3 "$file" | head -2
else
    exit_code=$?
    tail -12 "$file"
    exit "$exit_code"
fi
