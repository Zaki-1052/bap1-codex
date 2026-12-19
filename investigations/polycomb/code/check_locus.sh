#!/usr/bin/env bash
# investigations/polycomb/code/check_locus.sh
# Independent follow-up measurements from completed source files. Preserve per-stage failures.
set -euo pipefail
tag=$1
fail=0
for pair in 'zic_sites' 'plot_zic' 'pif_spread' 'k36_sensitivity' 'ring' 'laas_compare all' 'laas_predict' 'shipman_test' 'quiet_rna'; do
    read -ra words <<<"$pair"
    name=${words[0]}
    args=("${words[@]:1}")
    echo "Start $name $(date -u +%FT%TZ)"
    if bash "$PC/code/log.sh" "${tag}_${name}" "$PY" -u "$PC/code/${name}.py" "${args[@]}"; then
        echo "Done $name"
    else
        echo "Failed $name $?"
        fail=$((fail+1))
    fi
done
echo "Failed stages $fail"
exit "$fail"
