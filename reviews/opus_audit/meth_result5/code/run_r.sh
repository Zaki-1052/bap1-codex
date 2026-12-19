#!/bin/bash
# research/reviews/opus_audit/meth_result5/code/run_r.sh
# Run an R script in the private mariner_env prefix without modifying it.
# Usage: bash run_r.sh script.R [args...]
set -euo pipefail
P=/data2/codex/work/environments/mariner_env
export OMP_NUM_THREADS=3 OPENBLAS_NUM_THREADS=3 MKL_NUM_THREADS=3
export TMPDIR=/data2/codex/work/scratch/opus_audit/meth_result5
exec conda run --prefix "$P" env R_LIBS_USER=$P/astra-R R_LIBS_SITE=$P/lib/R/library R_LIBS= Rscript --vanilla "$@"
