#!/usr/bin/env bash
# investigations/polycomb/code/adult_stages.sh
# Complete the age-interaction analyses after the eight adult H3K27me3 alignments pass.
set -euo pipefail
source "$(dirname "$0")/env.sh"
cd "$ASTRA_ROOT"
prefix=$1
start="${2:-fragment}"
[[ -s "$PC/results/raw_me3_summary.tsv" ]]
active=0
polycomb_adult_stage() {
    local key=$1
    shift
    if [[ $key == "$start" ]]; then active=1; fi
    if [[ $active == 0 ]]; then return; fi
    local label="${prefix}_${key}"
    echo "$(date -u +%FT%TZ) $label"
    if ! bash "$PC/code/log.sh" "$label" nice -n 10 "$@"; then
        tail -14 "$PC/logs/$label.log"
        exit 1
    fi
    grep -q '^exit 0 at ' "$PC/logs/$label.log"
}
py=("$PY" -u)
r=("$MARINER/bin/Rscript" --vanilla)
polycomb_adult_stage fragment "${py[@]}" "$PC/code/fragment_quant.py" adult
polycomb_adult_stage raw "${py[@]}" "$PC/code/raw_stats.py" adult
polycomb_adult_stage input "${py[@]}" "$PC/code/precision_input.py" adult
for unit in adult interaction; do
    polycomb_adult_stage "fit_$unit" "${r[@]}" "$PC/code/precision_models.R" "$unit"
    polycomb_adult_stage "results_$unit" "${py[@]}" "$PC/code/precision_summary.py" "$unit"
done
polycomb_adult_stage age "${py[@]}" "$PC/code/age_interaction.py" raw
polycomb_adult_stage scales "${py[@]}" "$PC/code/age_scales.py" raw
polycomb_adult_stage sidecounts "${py[@]}" "$PC/code/side_counts.py" adult
polycomb_adult_stage sideeffects "${py[@]}" "$PC/code/side_inference.py" raw
polycomb_adult_stage sideoccurrence "${py[@]}" "$PC/code/side_sites.py" raw
polycomb_adult_stage conditional "${py[@]}" "$PC/code/conditional_shift.py" raw
polycomb_adult_stage plot "${py[@]}" "$PC/code/plot_timing.py" raw
polycomb_adult_stage gene "${py[@]}" "$PC/code/gene_fragments.py" adult
polycomb_adult_stage geneage "${py[@]}" "$PC/code/gene_fragments.py" age
polycomb_adult_stage coding "${py[@]}" "$PC/code/coding_counts.py" adult
polycomb_adult_stage models "${r[@]}" "$PC/code/coding_models.R" adult
polycomb_adult_stage contrasts "${py[@]}" "$PC/code/coding_contrasts.py" adult
polycomb_adult_stage paper "${py[@]}" "$PC/code/paper_examples.py" adult
if [[ $active == 0 ]]; then echo "Unknown start $start"; exit 2; fi
echo "$(date -u +%FT%TZ) verified stage exits for adult H3K27me3"
