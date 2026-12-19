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
    # Only after BOTH former read jobs have produced their full tables can the ESC
    # alignment expand to seven workers. Leave one core for downstream calculations.
    if [[ -s "$PC/results/parmar_complete.tsv" && -s "$PC/results/mask_h3k27_complete.tsv" &&
          -s "$PC/results/conway_parallel_full_2_4_5_6_7.tsv" ]]; then
        [[ $(wc -l < "$PC/results/parmar_complete.tsv") == 5 ]]
        [[ $(wc -l < "$PC/results/mask_h3k27_complete.tsv") == 17 ]]
        [[ $(wc -l < "$PC/results/conway_parallel_full_2_4_5_6_7.tsv") == 11 ]]
        n=7
    fi
fi
# During closeout the paired series stops after its 13th completed profile.
if [[ -f "$PC/logs/closeout_limits.tsv" && -s "$PCWORK/mask_pairs/SRR37101506_complete.json" ]]; then
    n=4
    if [[ -s "$PC/results/parmar_complete.tsv" ]]; then n=7; fi
fi
idx=1
while [[ -e "$PC/logs/esc_full_step_$idx.log" ]]; do idx=$((idx+1)); done
file="$PC/logs/esc_full_step_$idx.log"
printf 'stage %s ' "$idx"
driver="$PC/code/conway_align.py"
release="$PC/logs/conway_worker_release.tsv"
if [[ -s "$release" && -s "$PC/logs/conway_lookahead_check.log" ]]; then
    earliest=$(tail -n1 "$release" | cut -f1)
    [[ -n "$earliest" ]]
    if [[ ! "$(date -u +%FT%TZ)" < "$earliest" ]] && grep -q '^exit 0 at ' "$PC/logs/conway_lookahead_check.log"; then
        driver="$PC/code/conway_interleaved.py"
    fi
fi
if [[ -f "$PC/logs/conway_collection_limits.tsv" && $driver != "$PC/code/conway_interleaved.py" ]]; then
    echo "The collection-limited operation needs the tested staging wrapper." >&2
    exit 2
fi
if bash "$PC/code/log.sh" "esc_full_step_$idx" env CONWAY_REFERENCE=full "$PY" -u "$driver" --threads "$n" --portion "$portion"; then
    tail -3 "$file" | head -2
else
    code=$?
    tail -14 "$file"
    exit "$code"
fi
