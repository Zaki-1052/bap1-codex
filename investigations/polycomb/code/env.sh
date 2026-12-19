# investigations/polycomb/code/env.sh
# Source in bash, preserving relocation controls from the main environment.
source "$(dirname "${BASH_SOURCE[0]}")/../../../code/activate.sh"
export PC="${RESEARCH}/investigations/polycomb" PCWORK="${WORK}/retained/polycomb"
export TMPDIR="${WORK}/scratch/polycomb" POLARS_MAX_THREADS=1
export XDG_CACHE_HOME="${TMPDIR}/cache" PIP_CACHE_DIR="${TMPDIR}/pip" MPLCONFIGDIR="${TMPDIR}/matplotlib"
export PYTHONPATH="${PC}/code:${PYTHONPATH}"
mkdir -p "$TMPDIR" "$PCWORK" "$XDG_CACHE_HOME" "$PIP_CACHE_DIR" "$MPLCONFIGDIR" "$PC"/{logs,results,figures}
