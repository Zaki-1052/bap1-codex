#!/usr/bin/env bash
# investigations/polycomb/code/shipman_step.sh
# Exactly one bounded sample preparation or alignment operation, with verified resume points.
set -eu
source "$(dirname "$0")/env.sh"
i=1
while [[ -f "$PC/logs/external_read_$i.log" ]];do i=$((i+1));done
if bash "$PC/code/log.sh" "external_read_$i" "$PY" -u "$PC/code/shipman_input.py" step;then
    tail -2 "$PC/logs/external_read_$i.log"
else
    status=$?
    tail -14 "$PC/logs/external_read_$i.log"
    exit "$status"
fi
