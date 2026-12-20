#!/usr/bin/env bash
# reviews/synthesis_region_check/code/check.sh
# Re-run the portable stages and compare every regenerated file to the study copy.
set -euo pipefail
cd "$(dirname "$0")"/..
source ../../code/activate.sh
label=${1:?new run label}
out="$WORK/scratch/synthesis_region_check/$label"
mkdir -p "$(dirname "$out")"
mkdir "$out"
log="logs/check_$label.log"
( set -C; : >"$log" )
exec >>"$log" 2>&1
trap 'status=$?; date -u; echo exit "$status"' EXIT
echo "bash code/check.sh $label"
date -u
bash code/run.sh shape "$label" "$out" &
shape_pid=$!
bash code/run.sh estimates "$label" "$out"
bash code/run.sh rank "$label" "$out"
bash code/run.sh plot "$label" "$out"
bash code/run.sh signs "$label" "$out"
bash code/run.sh models "$label" "$out"
wait "$shape_pid"
for f in "$out"/*; do
    name=$(basename "$f")
    cmp "results/$name" "$f"
    sha256sum "results/$name"
done
test "$(find "$out" -type f | wc -l)" -eq 19
