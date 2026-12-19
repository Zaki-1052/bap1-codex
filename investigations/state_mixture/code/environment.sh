# investigations/state_mixture/code/environment.sh
# Source from Bash. Paths can be relocated with the parent project's environment.
source "$(dirname "${BASH_SOURCE[0]}")"/../../../code/activate.sh
export MIX="$RESEARCH/investigations/state_mixture"
export TMPDIR="$WORK/scratch/state_mixture" SB="$WORK/retained/state_mixture"
export XDG_CACHE_HOME="$TMPDIR/cache" PIP_CACHE_DIR="$TMPDIR/cache/pip" MPLCONFIGDIR="$TMPDIR/cache/matplotlib"
export POLARS_MAX_THREADS=1 ARROW_NUM_THREADS=1 NUMEXPR_MAX_THREADS=1 BLIS_NUM_THREADS=1
mkdir -p "$SB" "$TMPDIR" "$XDG_CACHE_HOME" "$MPLCONFIGDIR" "$MIX"/{logs,results,figures}
