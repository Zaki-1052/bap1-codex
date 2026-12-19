#!/bin/bash
# research/reviews/opus_audit/hic_outside_note/code/run_fithic_recompute.sh
# Runs fithic_bias_recompute.py for the four 100 kb FitHiC2 trans runs, one at a time, single-threaded.
set -euo pipefail
OUT=/data2/codex/research/reviews/opus_audit/hic_outside_note/results/fithic
mkdir -p "$OUT"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
PY=/data2/codex/work/environments/astra/bin/python
for tp in adult P13; do for c in ctrl mut; do
  echo "START $tp $c $(date -u +%FT%TZ)"
  $PY /data2/codex/research/reviews/opus_audit/hic_outside_note/code/fithic_bias_recompute.py $tp $c "$OUT"
  echo "END $tp $c $(date -u +%FT%TZ) rc=$?"
done; done
