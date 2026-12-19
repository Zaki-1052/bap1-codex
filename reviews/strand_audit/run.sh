#!/bin/bash
# reviews/strand_audit/run.sh
set -euo pipefail
cd "$(dirname "$0")"
source ../../code/activate.sh
export TMPDIR="$WORK/scratch/strand_audit" POLARS_MAX_THREADS=1
export XDG_CACHE_HOME="$TMPDIR" MPLCONFIGDIR="$TMPDIR" PIP_CACHE_DIR="$TMPDIR"
mkdir -p "$TMPDIR" "$WORK/retained/strand_audit" results logs
for job in "$@"; do
  log=logs/"$job.log"
  {
    echo "Started $(date -u --iso-8601=seconds)"
    echo "STRAND_REUSE=${STRAND_REUSE:-0}"
    echo "STRAND_COMPLETED=${STRAND_COMPLETED:-0}"
    echo "$PY -u $job.py"
    sha256sum "$job.py" run.sh
    status=0
    "$PY" -u "$job.py" || status=$?
    echo "Ended $(date -u --iso-8601=seconds) exit=$status"
  } >> "$log" 2>&1
  if (( status != 0 )); then tail "$log"; exit "$status"; fi
done
