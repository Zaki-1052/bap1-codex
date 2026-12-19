#!/usr/bin/env bash
# investigations/polycomb/code/validate.sh
# Repeat the defined analyses with unique logs. Retain each exit even on failure.
set -euo pipefail
source "$(dirname "$0")/env.sh"
use=$1
tag=$2
case "$use" in training|holdout|all) ;; *) echo 'use training, holdout or all' >&2; exit 2 ;; esac
status=0
stage() {
    local name="$1"
    shift
    local logfile="${use}_${tag}_${name}"
    date -u +%FT%TZ
    echo "Starting $logfile"
    if bash "$PC/code/log.sh" "$logfile" nice -n 8 "$PY" -u "$@"; then
        echo "Completed $logfile"
    else
        echo "FAILED $logfile"
        tail -8 "$PC/logs/$logfile.log"
        status=1
    fi
}
stage joint "$PC/code/joint.py" "$use"
stage split "$PC/code/k36split.py" "$use"
stage scales "$PC/code/scales.py" "$use"
stage genes "$PC/code/genes_link.py" "$use"
stage count_check "$PC/code/count_validation.py" "$use"
stage historic_units "$PC/code/gene_units.py" "$use"
stage external "$PC/code/external_response.py" "$use"
stage branches "$PC/code/branches.py" "$use"
stage forecast "$PC/code/forecast.py" "$use"
if [[ $use != all ]]; then
    stage ridge "$PC/code/models.py" "$use" ridge
    stage tree "$PC/code/models.py" "$use" tree
fi
stage contacts "$PC/code/partners.py" "$use" --step build
if grep -q '^exit 0 ' "$PC/logs/${use}_${tag}_contacts.log"; then
    stage contacttest "$PC/code/partners.py" "$use" --step test
fi
exit "$status"
