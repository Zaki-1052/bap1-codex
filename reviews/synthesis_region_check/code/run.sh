#!/usr/bin/env bash
# reviews/synthesis_region_check/code/run.sh
set -euo pipefail
here=$(cd "$(dirname "$0")"/.. && pwd)
source "$here"/../../code/activate.sh
export JOBLIB_MULTIPROCESSING=0
export TMPDIR="$WORK/scratch/synthesis_region_check"
export XDG_CACHE_HOME="$TMPDIR/cache" PIP_CACHE_DIR="$TMPDIR/pip" MPLCONFIGDIR="$TMPDIR/mpl"
mkdir -p "$TMPDIR/cache"
cd "$here"
stage=${1:?sources, estimates, rank, models, shape, plot, or signs}
label=${2:?choose an unused run label}
out=${3:-"$here/results"}
case "$stage" in sources|estimates|rank|models|shape|plot|signs) ;; *) exit 2;; esac
log="logs/${stage}_${label}.log"
( set -C; : >"$log" )
exec >>"$log" 2>&1
trap 'status=$?; date -u; echo exit "$status"' EXIT
echo "bash code/run.sh $stage $label $out"
date -u
sha256sum code/*.py code/run.sh plan.md
echo "$PY"
"$PY" -u "code/$stage.py" "$out"
