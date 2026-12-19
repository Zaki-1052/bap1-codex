#!/usr/bin/env bash
# investigations/polycomb/code/pif_validate.sh
set -eu
label=$1
for scope in holdout all; do
    tasks=(test tail compare)
    if [[ $scope == holdout ]]; then tasks=(maps "${tasks[@]}"); fi
    for stage in "${tasks[@]}"; do
        echo "$(date -u +%FT%TZ) $stage $scope"
        bash "$PC/code/log.sh" "${label}_${stage}_${scope}" "$PY" -u "$PC/code/pif_${stage}.py" "$scope"
    done
done
