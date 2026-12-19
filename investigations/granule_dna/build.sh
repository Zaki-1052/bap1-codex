#!/usr/bin/env bash
# investigations/granule_dna/build.sh
set -euo pipefail
src="$RESEARCH/investigations"
d="$WORK/retained/granule_dna"
mkdir -p "$d"
g++ --version
sha256sum "$src"/tet_reference/code/{map40,full_map}.cpp "$src"/granule_dna/oriented.cpp
g++ -std=c++17 -Wall -O3 -fPIC -shared "$src/granule_dna/oriented.cpp" -lz -o "$d/oriented.so"
sha256sum "$d"/oriented.so
