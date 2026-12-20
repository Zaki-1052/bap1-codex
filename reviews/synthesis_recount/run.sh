#!/usr/bin/env bash
# reviews/synthesis_recount/run.sh
set -euo pipefail
base=$(cd "$(dirname "$0")" && pwd)
source "$base/../../code/activate.sh"
cd "$base"
export TMPDIR="$WORK/scratch/synthesis_recount" POLARS_MAX_THREADS=2 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
mkdir -p "$TMPDIR" logs results
label="${1:?supply a log label}"
phase="${2:?supply the script stem}"
[[ "$label" =~ ^[[:alnum:]_-]+$ && "$phase" =~ ^[[:alnum:]_-]+$ && ! -e logs/"$label".log ]]
exec >"logs/$label.log" 2>&1
trap 'echo exit=$?; date -u --iso-8601=seconds' EXIT
printf 'bash run.sh %q %q\n' "$label" "$phase"
date -u --iso-8601=seconds
sha256sum run.sh code/"$phase".py code/paths.py
"$PY" -u "code/$phase.py"
