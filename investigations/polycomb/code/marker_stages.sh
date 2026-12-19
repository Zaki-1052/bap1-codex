#!/usr/bin/env bash
# investigations/polycomb/code/marker_stages.sh
# Run one complete marker panel with single-threaded, independently logged stages.
set -euo pipefail
source "$(dirname "$0")/env.sh"
cd "$ASTRA_ROOT"
label=$1
prefix=$2
start="${3:-fragment}"
active=0
case "$label" in ac|ub|me1|normal|k4) ;; *) echo "Choose ac, ub, me1, normal or k4"; exit 2 ;; esac
polycomb_mark_stage() {
    local step=$1
    shift
    if [[ $step == "$start" ]]; then active=1; fi
    if [[ $active == 0 ]]; then return; fi
    local entry="${prefix}_${step}"
    echo "$(date -u +%FT%TZ) $entry"
    if ! bash "$PC/code/log.sh" "$entry" nice -n "${POLYCOMB_NICE:-12}" "$@"; then
        tail -16 "$PC/logs/$entry.log"
        exit 1
    fi
    if ! grep -q '^exit 0 at ' "$PC/logs/$entry.log"; then exit 2; fi
}
# The script-level roster tests require the complete public set. An unbalanced panel
# is unavoidable only for K4. Its four controls and three mutants are explicitly checked.
"$PY" - "$label" <<'PY'
from coding_counts import roster
import sys
q=roster(sys.argv[1])
print(q[['key','label','age','sex','collection']].to_string(index=False),flush=True)
PY
py=("$PY" -u)
if [[ $label == normal ]]; then
    polycomb_mark_stage fragment "${py[@]}" "$PC/code/coding_counts.py" reference
elif [[ $label == k4 ]]; then
    polycomb_mark_stage fragment "${py[@]}" "$PC/code/fragment_quant.py" k4 --partial
else
    polycomb_mark_stage fragment "${py[@]}" "$PC/code/fragment_quant.py" "$label"
    polycomb_mark_stage raw "${py[@]}" "$PC/code/raw_stats.py" "$label"
fi
if [[ $label != normal ]]; then
    polycomb_mark_stage gene "${py[@]}" "$PC/code/gene_fragments.py" "$label"
fi
if [[ $label != k4 ]]; then
    polycomb_mark_stage paper "${py[@]}" "$PC/code/paper_examples.py" "$label"
fi
polycomb_mark_stage coding "${py[@]}" "$PC/code/coding_counts.py" "$label"
if [[ $label != k4 ]]; then
    polycomb_mark_stage models "$MARINER/bin/Rscript" --vanilla "$PC/code/coding_models.R" "$label"
fi
polycomb_mark_stage contrasts "${py[@]}" "$PC/code/coding_contrasts.py" "$label"
if [[ $label != k4 ]]; then
    polycomb_mark_stage sides "${py[@]}" "$PC/code/me1_sides.py" "$label" count
    polycomb_mark_stage sideeffects "${py[@]}" "$PC/code/me1_sides.py" "$label" read
fi
if [[ $label == me1 ]]; then
    polycomb_mark_stage release "${py[@]}" "$PC/code/coding_joint.py" release
fi
if [[ $active == 0 ]]; then echo "Unknown start $start for $label"; exit 2; fi
echo "$(date -u +%FT%TZ) verified stage exits for $label"
