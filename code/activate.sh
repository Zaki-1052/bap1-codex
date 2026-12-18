# research/code/activate.sh
# Source from Bash. Override ASTRA_ROOT and RESEARCH for a relocated copy.
export RESEARCH="${RESEARCH:-$(cd "$(dirname "${BASH_SOURCE[0]}")"/.. && pwd)}"
export ASTRA_ROOT="${ASTRA_ROOT:-$(dirname "$RESEARCH")}"
export REPOS="${REPOS:-$ASTRA_ROOT/repos}" WORK="${WORK:-$ASTRA_ROOT/work}"
export TMPDIR="$WORK/scratch" XDG_CACHE_HOME="$WORK/cache" PIP_CACHE_DIR="$WORK/cache/pip" MPLCONFIGDIR="$WORK/cache/matplotlib"
export PYTHONNOUSERSITE=1 PYTHONDONTWRITEBYTECODE=1 MPLBACKEND=Agg
export PY="${PY:-$WORK/environments/astra/bin/python}" MARINER="${MARINER:-$WORK/environments/mariner_env}"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 POLARS_MAX_THREADS="${POLARS_MAX_THREADS:-4}"
export R_LIBS_USER="$MARINER/astra-R" R_LIBS_SITE="$MARINER/lib/R/library"
unset R_LIBS
export PYTHONPATH="$RESEARCH/code/core${PYTHONPATH:+:$PYTHONPATH}"
