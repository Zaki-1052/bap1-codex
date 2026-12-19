#!/usr/bin/env bash
# investigations/polycomb/code/archive_step.sh
# Use after byte-for-byte verification on SRR26115384 and termination of the former ENA worker.
set -eu
source "$(dirname "$0")/env.sh"
i=1
while [[ -f "$PC/logs/archive_step_$i.log" ]];do i=$((i+1));done
if bash "$PC/code/log.sh" "archive_step_$i" "$PY" -u "$PC/code/shipman_archive.py" step;then
    tail -2 "$PC/logs/archive_step_$i.log"
else
    status=$?
    tail -14 "$PC/logs/archive_step_$i.log"
    exit "$status"
fi
