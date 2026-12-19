# investigations/nanopore/activate.sh
source "$(dirname "${BASH_SOURCE[0]}")/../../code/activate.sh"
export PROJ="$RESEARCH/investigations/nanopore"
export KEEP="$WORK/retained/nanopore" DL="$WORK/downloads/nanopore" TMPDIR="$WORK/scratch/nanopore"
export MPLCONFIGDIR="$TMPDIR/matplotlib" XDG_CACHE_HOME="$TMPDIR/cache" PIP_CACHE_DIR="$TMPDIR/cache/pip"
export POLARS_MAX_THREADS=1 ARROW_NUM_THREADS=1 RAYON_NUM_THREADS=1 BLIS_NUM_THREADS=1
mkdir -p "$KEEP" "$DL" "$TMPDIR" "$PROJ/logs" "$PROJ/results" "$PROJ/figures"
cd "$PROJ" || return 1
