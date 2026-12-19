#!/usr/bin/env bash
# investigations/polycomb/code/one_chunk.sh
set -euo pipefail
source "$(dirname "$0")/env.sh"
idx=1
while [[ -e $PC/logs/chunk_$idx.log ]]; do idx=$((idx+1)); done
file=$PC/logs/chunk_$idx.log
printf 'stage %s ' "$idx"
if bash "$PC/code/log.sh" "chunk_$idx" "$PY" -u "$PC/code/one_chunk.py"; then
    tail -3 "$file" |head -2
else
    exit_code=$?
    tail -8 "$file"
    exit "$exit_code"
fi
