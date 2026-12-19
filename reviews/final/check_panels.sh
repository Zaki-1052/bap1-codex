#!/usr/bin/env bash
# reviews/final/check_panels.sh
set -euo pipefail
source "$(dirname "$0")/../../code/activate.sh"
d="$RESEARCH/reviews/final"
export TMPDIR="$WORK/scratch/source_audit"
mkdir -p "$TMPDIR"
g++ --version
sha256sum "$d/scan_starts.cpp" "$d/panel_recount.R"
g++ -std=c++17 -Wall -Wextra -Werror -O3 "$d/scan_starts.cpp" -o "$TMPDIR/scan_starts"
"$MARINER/bin/Rscript" --vanilla "$d/panel_recount.R" "$TMPDIR/scan_starts"
