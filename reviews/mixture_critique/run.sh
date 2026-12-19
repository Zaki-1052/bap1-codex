#!/bin/bash
# reviews/mixture_critique/run.sh
set -euo pipefail
source research/reviews/mixture_critique/env.sh
name="$1"
program="$2"
shift 2
log="$REVIEW/logs/$name.log"
if [[ -e "$log" ]]; then echo "Choose an unused log name" >&2; exit 1; fi
exec >"$log" 2>&1
date -u
trap 'status=$?; date -u; echo "exit_code=$status"' EXIT
cd "$REVIEW"
sha256sum "$program"
set -x
"$PY" -u "$program" "$@"
