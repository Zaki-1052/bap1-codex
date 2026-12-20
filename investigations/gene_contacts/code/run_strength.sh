#!/usr/bin/env bash
# investigations/gene_contacts/code/run_strength.sh
set -euo pipefail
cd "$(dirname "$0")"/..
prefix="$1"
jobs=()
for label in grid peak negative; do
    bash code/run.sh "${prefix}_${label}" code/strength.py "$label" &
    jobs+=("$!")
done
res=0
for j in "${jobs[@]}"; do wait "$j" || res=$?; done
exit "$res"
