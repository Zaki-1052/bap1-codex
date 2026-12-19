#!/usr/bin/env bash
# reviews/paper_supplement/run.sh
# Run from /data2/codex. Optional first argument directs outputs to another review directory.
set -euo pipefail
source research/code/activate.sh
here="$RESEARCH/reviews/paper_supplement"
out="${1:-$here}"
paper=/data2/rs_256/hic/cool/paper
overlap=/data2/rs_256/workdir/overlap
mkdir -p "$out" "$WORK/scratch/paper_supplement"
export TMPDIR="$WORK/scratch/paper_supplement"
export XDG_CACHE_HOME="$TMPDIR" PIP_CACHE_DIR="$TMPDIR" MPLCONFIGDIR="$TMPDIR" POLARS_MAX_THREADS=1
export JOBLIB_MULTIPROCESSING=0
"$PY" -u "$here/scope.py" "$paper" "$out" > "$out/scope.log" 2>&1
"$PY" -u "$here/stage.py" "$paper" "$out" > "$out/stage.log" 2>&1
"$PY" -u "$here/test_patch.py" "$paper" > "$out/test_patch.log" 2>&1
"$MARINER/bin/Rscript" --vanilla "$here/replay.R" "$paper" "$overlap" "$out" > "$out/replay.log" 2>&1
"$PY" -u "$here/extract.py" "$paper" > "$out/extract.log" 2>&1
"$PY" -u "$here/recount.py" "$paper" "$overlap" "$out" > "$out/recount.log" 2>&1
"$PY" -u "$here/verify.py" "$out" > "$out/verify.log" 2>&1
printf 'S1F audit and separate S9 label check completed. Results in %s\n' "$out"
