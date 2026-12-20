#!/usr/bin/env bash
# research/reviews/synthesis_activity/code/replay.sh
# Use copied code, untouched biological inputs, new logs and a new results directory.
set -euo pipefail
original="$RESEARCH/reviews/synthesis_activity"
export ACTIVITY_DIR="${1:?Supply a new working directory under work/scratch/synthesis_activity}"
[[ "$ACTIVITY_DIR" = "$WORK"/scratch/synthesis_activity/* && ! -e "$ACTIVITY_DIR" ]] || exit 2
mkdir -p "$ACTIVITY_DIR"/{results,logs,figures}
cp -r "$original/code" "$ACTIVITY_DIR"
cd "$ACTIVITY_DIR"
echo "Replay from $original to $ACTIVITY_DIR at $(date -u -Iseconds)"
# Make sure a nonzero status is faithfully reported in the log.
failure=0
PY=false bash code/run_stage.sh check _failure_check || failure=$?
test "$failure" == 1
grep -E 'exit 1$' logs/check_failure_check.log
cp "$original"/results/{matrix.parquet,libraries.tsv} results/
for stage in sources bounds history curves sensitivity transfer geography figures check; do
  echo "Running $stage"
  bash code/run_stage.sh "$stage"
  tail -1 "logs/$stage.log"
done
for path in "$original"/results/* "$original"/figures/*png; do
  name="${path#"$original"/}"
  if [[ "$name" == *.gz ]]; then
    cmp <(gzip -dc "$path") <(gzip -dc "$name")
  else
    cmp "$path" "$name"
  fi
  echo "MATCH $name"
done
echo "Replay complete $(date -u -Iseconds)"
