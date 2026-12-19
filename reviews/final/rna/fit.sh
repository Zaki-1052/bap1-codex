#!/usr/bin/env bash
# reviews/final/rna/fit.sh
set -euo pipefail
source "$(dirname "$0")/../../../code/activate.sh"
d="$RESEARCH/reviews/final/rna"
export TMPDIR="$WORK/scratch/review_rna" R_LIBS_USER="$WORK/retained/rna/empty_r_user"
mkdir -p "$TMPDIR" "$R_LIBS_USER"
unset R_LIBS_SITE
sha256sum "$d/equal_n.R" "$RESEARCH/investigations/rna/analyze_salmon.R"
conda_run="${CONDA_EXE:-/home/ubuntu/miniconda3/bin/conda}"
"$conda_run" run --no-capture-output --prefix "${CLEAVE_PREFIX:-/home/ubuntu/miniconda3/envs/cleave}" \
    Rscript --vanilla "$d/equal_n.R" "${1:-4}"
