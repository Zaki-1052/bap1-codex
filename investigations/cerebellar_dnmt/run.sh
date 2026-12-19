#!/usr/bin/env bash
# investigations/cerebellar_dnmt/run.sh
set -eu
here="$(cd "$(dirname "$0")" && pwd)"
source "$here/../../code/activate.sh"
cd "$here"
export TMPDIR="$WORK/scratch/cerebellar_dnmt" POLARS_MAX_THREADS=2
export XDG_CACHE_HOME="$TMPDIR/cache" PIP_CACHE_DIR="$TMPDIR/cache/pip" MPLCONFIGDIR="$TMPDIR/cache/matplotlib"
mkdir -p "$TMPDIR" logs results
for stage in "$@"; do
    [[ "$stage" =~ ^(extract|measure|balance|check|conditional|figure|audit|prefetch|raw_sources|raw_map|raw_summary)$ ]] || exit 1
    log="logs/$stage.log"
    (
        date -u
        echo "$PY -u $stage.py"
        code=0
        "$PY" -u "$stage.py" || code=$?
        echo "exit $code"
        date -u
        exit "$code"
    ) >"$log" 2>&1
done
