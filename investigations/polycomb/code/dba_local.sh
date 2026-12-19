#!/usr/bin/env bash
# investigations/polycomb/code/dba_local.sh
# Run only the pre-existing laboratory Bioconductor tools and write all caches privately.
set -euo pipefail
source "$(dirname "$0")/env.sh"
prefix=${DBA_PREFIX:-/home/ubuntu/miniconda3/envs/joint_state}
private="$TMPDIR/dba"
mkdir -p "$private"/{home,library,cache,config,data}
cd "$private"
exec env -u R_LIBS_USER -u R_LIBS_SITE -u R_LIBS conda run --prefix "$prefix" --no-capture-output \
   env HOME="$private/home" R_USER="$private/home" R_LIBS_USER="$private/library" \
       XDG_CACHE_HOME="$private/cache" XDG_CONFIG_HOME="$private/config" XDG_DATA_HOME="$private/data" \
       OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
       Rscript --vanilla "$@"
