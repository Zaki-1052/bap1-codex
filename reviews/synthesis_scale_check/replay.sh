#!/usr/bin/env bash
# reviews/synthesis_scale_check/replay.sh
# Invoke from the workspace root. Requires the research environment.
set -e -o pipefail
source research/code/activate.sh
project=research/reviews/synthesis_scale_check
export TMPDIR="$WORK/scratch/synthesis_scale_check" POLARS_MAX_THREADS=1
mkdir -p "$TMPDIR"
if [[ $# -eq 0 ]]; then
    set -- verify qualify
fi
for stage in "$@"
do
    case "$stage" in
        verify|qualify) ;;
        *) echo "Expected verify or qualify" >&2; exit 2 ;;
    esac
    {
        date -u
        echo "Running $stage"
        sha256sum "$project/verify.py" "$project/qualify.py" "$project/replay.sh"
        /usr/bin/time -v "$PY" "$project/$stage.py"
    } 2>&1 | tee "$project/$stage.log"
done
