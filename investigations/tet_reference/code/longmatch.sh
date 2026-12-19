#!/usr/bin/env bash
# investigations/tet_reference/code/longmatch.sh
set -euxo pipefail
app="$WORK/scratch/tet_reference/longmatch"
g++ -Wall -O3 -std=c++17 "$(dirname "$0")/longmatch.cpp" -lz -o "$app"
files=()
for run in "$@";do
  files+=("$WORK/downloads/tet_reference/$run.prefix" "$WORK/retained/tet_reference/$run")
done
"$app" "$WORK/reference_data/mm10.fa" "${files[@]}"
