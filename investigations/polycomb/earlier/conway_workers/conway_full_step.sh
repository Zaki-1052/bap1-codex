#!/usr/bin/env bash
# investigations/polycomb/code/conway_full_step.sh
# Continue one verified full-reference mESC stage. This never reuses the pilot alignment products.
set -euo pipefail
source "$(dirname "$0")/env.sh"
export CONWAY_REFERENCE=full
[[ -s "$PC/results/conway_full_probe.tsv" && -s "$PC/results/conway_full_reference.tsv" ]]
portion=$1
# Initial allocation is three adult, one normal, two paired mask, one ESC, one foreground.
# After adult completion, normal can use three and ESC two. After the mask panel
# or normal completes, ESC can use four. The mask panel then uses up to three.
n=1
if [[ -s "$PC/results/raw_me3_summary.tsv" ]]; then
    n=2
    if [[ -s "$PC/results/parmar_complete.tsv" || -s "$PC/results/mask_h3k27_complete.tsv" ]]; then n=4; fi
fi
idx=1
while [[ -e "$PC/logs/esc_full_step_$idx.log" ]]; do idx=$((idx+1)); done
file="$PC/logs/esc_full_step_$idx.log"
printf 'stage %s ' "$idx"
if bash "$PC/code/log.sh" "esc_full_step_$idx" env CONWAY_REFERENCE=full "$PY" -u "$PC/code/conway_align.py" --threads "$n" --portion "$portion"; then
    tail -3 "$file" | head -2
else
    code=$?
    tail -14 "$file"
    exit "$code"
fi
