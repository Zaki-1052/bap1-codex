# reviews/mixture_critique/env.sh
# Source from /data2/codex after the activating file is in place.
source research/code/activate.sh
export TMPDIR="$WORK/scratch/mixture_critique" POLARS_MAX_THREADS=1
export XDG_CACHE_HOME="$TMPDIR/cache" PIP_CACHE_DIR="$TMPDIR/pip" MPLCONFIGDIR="$TMPDIR/mpl" PYTHONPYCACHEPREFIX="$TMPDIR/pycache" ARROW_NUM_THREADS=1
export REVIEW="$RESEARCH/reviews/mixture_critique"
mkdir -p "$TMPDIR" "$REVIEW/logs" "$REVIEW/results"
