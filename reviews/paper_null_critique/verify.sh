#!/usr/bin/env bash
# reviews/paper_null_critique/verify.sh
set -euo pipefail
source "$(dirname "$0")/../../code/activate.sh"
export POLARS_MAX_THREADS=1 TMPDIR="$WORK/scratch/paper_null_critique" XDG_CACHE_HOME="$WORK/scratch/paper_null_critique"
mkdir -p "$TMPDIR"
cd "$RESEARCH/reviews/paper_null_critique"
g++ --version
sha256sum ../final/scan_starts.cpp ../final/panel_recount.R verify.py \
  "${LAB_RS:-/data2/rs_256}/hic/cool/paper/Figure1_domain_remodeling/results/panelC_overlap/HM_in_TAD_cmpt_fullpeak_combined_results.csv"
g++ -std=c++17 -Wall -Wextra -Werror -O3 ../final/scan_starts.cpp -o "$TMPDIR/scan_starts"
"$PY" -u verify.py
