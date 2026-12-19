# investigations/local_rna/env.sh
source "${RESEARCH:-/data2/codex/research}/code/activate.sh"
export TMPDIR="$WORK/scratch/local_rna" XDG_CACHE_HOME="$WORK/scratch/local_rna/cache" MPLCONFIGDIR="$WORK/scratch/local_rna/mpl" PIP_CACHE_DIR="$WORK/scratch/local_rna/pip" POLARS_MAX_THREADS=1
export JOBLIB_MULTIPROCESSING=0
