#!/usr/bin/env bash
# investigations/four_dna/run.sh
set -euo pipefail
here="$(cd "$(dirname "$0")" && pwd)"
source "$here/../../code/activate.sh"
export TMPDIR="$WORK/scratch/four_dna" POLARS_MAX_THREADS=1 ARROW_NUM_THREADS=1
export XDG_CACHE_HOME="$TMPDIR/cache" MPLCONFIGDIR="$TMPDIR/plotcache" PIP_CACHE_DIR="$TMPDIR/pip"
mkdir -p "$TMPDIR" "$here"/{logs,results}
cd "$here"
task="$1"
log="logs/$task${2:+_$2}.log"
set -o noclobber
exec > "$log" 2>&1
trap 'echo "exit $? at $(date -u +%FT%TZ)"' EXIT
date -u +%FT%TZ
printf 'cwd %s\npython %s\nscript %s.py\n' "$PWD" "$PY" "$task"
sha256sum run.sh *.py ../polycomb/code/cross_design.py
"$PY" -u -c 'import sys,numpy,pandas,pyarrow,scipy;print(sys.version, numpy.__version__, pandas.__version__, pyarrow.__version__, scipy.__version__)'
"$PY" -u "$task.py"
