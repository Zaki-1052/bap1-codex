# investigations/architecture/code/start.sh
# Source from workspace root after loading the shared paths.
source research/code/activate.sh
export A="$RESEARCH/investigations/architecture" W="$WORK/retained/architecture" T="$WORK/scratch/architecture" D="$WORK/downloads/nuclear"
mkdir -p "$A"/{figures,results,logs} "$W" "$T"
export TMPDIR="$T" XDG_CACHE_HOME="$T" MPLCONFIGDIR="$T" PIP_CACHE_DIR="$T" POLARS_MAX_THREADS=2
export LAB_RS="${LAB_RS:-/data2/rs_256}"
