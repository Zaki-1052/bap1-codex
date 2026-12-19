#!/usr/bin/env bash
# investigations/tet_reference/code/index.sh
set -euxo pipefail
bin="$WORK/scratch/tet_reference/map40"
head -n 1 "$WORK/reference_data/mm10.fa"
g++ --version
g++ -std=c++17 -Wall -O3 "$(dirname "$0")/map40.cpp" -lz -o "$bin"
"$bin" "$WORK/reference_data/mm10.fa" "$WORK/retained/tet_reference/unique40.bin"
