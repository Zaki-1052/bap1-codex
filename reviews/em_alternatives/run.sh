#!/usr/bin/env bash
# research/reviews/em_alternatives/run.sh
# From workspace root call bash research/reviews/em_alternatives/run.sh script_stem [log_stem]
set -euo pipefail
source research/code/activate.sh
export TMPDIR="$WORK/scratch/em_alternatives"
export XDG_CACHE_HOME="$TMPDIR/cache" PIP_CACHE_DIR="$TMPDIR/pip" MPLCONFIGDIR="$TMPDIR/matplotlib"
export JOBLIB_TEMP_FOLDER="$TMPDIR" POLARS_MAX_THREADS=1 ARROW_NUM_THREADS=1
export PYTHONPATH="$RESEARCH/investigations/em_strands:$PYTHONPATH"
review="$RESEARCH/reviews/em_alternatives"
mkdir -p "$TMPDIR" "$review/results" "$review/logs"
log="$review/logs/${2:-$1}.log"
if [[ -e "$log" ]]; then echo "$log exists, use a new log_stem" >&2; exit 1; fi
exec > "$log" 2>&1
trap 'printf "exit %d on %s\n" "$?" "$(date -u +%FT%TZ)"' EXIT
date -u +%FT%TZ
printf 'cwd %s\nrun %s -u %s/%s.py\n' "$PWD" "$PY" "$review" "$1"
sha256sum "$review"/*.py "$review/run.sh" "$RESEARCH"/investigations/em_strands/{release,primary,join}.py "$RESEARCH"/investigations/direction/paired.py
"$PY" -c 'import sys,platform,numpy,scipy,pandas,pyarrow;print(sys.version,platform.platform(),numpy.__version__,scipy.__version__,pandas.__version__,pyarrow.__version__)'
"$PY" -u "$review/$1.py"
