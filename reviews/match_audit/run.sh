#!/usr/bin/env bash
# reviews/match_audit/run.sh
set -euo pipefail
source research/code/activate.sh
export TMPDIR="$WORK/scratch/match_audit" POLARS_MAX_THREADS=1
export XDG_CACHE_HOME="$TMPDIR/cache" MPLCONFIGDIR="$TMPDIR/matplotlib"
mkdir -p "$TMPDIR"
d="$RESEARCH/reviews/match_audit"
for task in "$@"
do
  (
    trap 'echo "exit_code=$?"; date -u' EXIT
    date -u
    echo "$PY -u $d/$task.py"
    sha256sum "$d/$task.py" "$d/run.sh"
    "$PY" -u "$d/$task.py"
  ) >> "$d/$task.log" 2>&1
done
