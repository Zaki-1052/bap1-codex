#!/usr/bin/env bash
# research/reviews/synthesis_activity/code/run_stage.sh
set -euo pipefail
: "${PY:?Source research/code/activate.sh from the workspace first.}"
d="${ACTIVITY_DIR:-$RESEARCH/reviews/synthesis_activity}"
export TMPDIR="$WORK/scratch/synthesis_activity" XDG_CACHE_HOME="$WORK/scratch/synthesis_activity/cache" MPLCONFIGDIR="$WORK/scratch/synthesis_activity/matplotlib"
mkdir -p "$TMPDIR" "$XDG_CACHE_HOME" "$MPLCONFIGDIR" "$d"/{logs,results,figures}
cd "$d"
stage="$1"
suffix="${2:-}"
file="logs/${stage}${suffix}.log"
test ! -e "$file" || { echo "Log exists, specify a new suffix." >&2; exit 1; }
(
 echo "UTC start $(date -u -Iseconds)"
 echo "Running $PY code/$stage.py"
 sha256sum "code/$stage.py"
 result=0
 "$PY" "code/$stage.py" || result=$?
 printf 'UTC end %s exit %s\n' "$(date -u -Iseconds)" "$result"
 exit "$result"
) > "$file" 2>&1
