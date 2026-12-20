#!/usr/bin/env bash
# reviews/synthesis_gene_check/code/run.sh
# From a prepared research root, preserve distinct log files for every rerun.
set -euo pipefail
cd "$(dirname "$0")"/..
source ../../code/activate.sh
export TMPDIR="$WORK/scratch/synthesis_gene_check"
mkdir -p "$TMPDIR" results logs
export XDG_CACHE_HOME="$TMPDIR/cache" MPLCONFIGDIR="$TMPDIR/mpl" PYARROW_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
label=$1
shift
log="logs/$label.log"
test ! -e "$log" || { echo "Use a fresh log stem" >&2; exit 2; }
exec > "$log" 2>&1
trap 'rc=$?; date -u; echo "exit=$rc"' EXIT
date -u
printf '%q ' bash code/run.sh "$label" "$@"; echo
sha256sum code/*
"$PY" - <<'PY'
import sys, importlib.metadata as m
print(sys.version,sys.executable)
for name in ['numpy','pandas','bioframe','pyarrow','scipy','matplotlib']:
    print(name,m.version(name))
PY
"$PY" -u "$@"
