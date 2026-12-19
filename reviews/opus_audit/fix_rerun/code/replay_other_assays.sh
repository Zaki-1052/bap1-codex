#!/bin/bash
# research/reviews/opus_audit/fix_rerun/code/replay_other_assays.sh
# Verification only: replay other_assays stages 4-10 (run_all.sh "summaries" stage minus verify_me3_identity.py)
# on a scratch copy of other_assays/{code,manifests,results/counts_*.tsv}, then diff every output with the
# in-place results. Shows that these outputs do not depend on work/retained/opus/fragments.
# Usage: bash replay_other_assays.sh REPLAY_DIR
set -euo pipefail
RP=$1; OA=/data2/codex/research/investigations/ub_composition/other_assays
PY=/data2/codex/work/environments/astra/bin/python
export MPLCONFIGDIR=/data2/codex/work/cache/mpl OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
cd "$RP"
COUNTS=(results/counts_RING1B_adult_pairs.tsv results/counts_H3K27me3_P12_pairs.tsv results/counts_H2AK119ub_P12_pairs.tsv
        results/counts_H3K27me3_adult_pairs.tsv results/counts_RING1B_adult_samtools.tsv results/counts_H2AK119ub_P12_samtools.tsv)
for step in "summarize_other.py ${COUNTS[*]}" snr_diagnostic.py hox.py class_overlay.py class_overlay_snr.py key_numbers.py figure.py; do
  s=${step%% *}
  echo "# $(date -u +%FT%TZ) start $step"
  $PY -B code/$step > logs/${s%.py}.log 2>&1
  echo "# $(date -u +%FT%TZ) exit $? $s"
done
echo "# $(date -u +%FT%TZ) diff against $OA/results"
n=0; d=0
for f in results/*.tsv; do
  b=$(basename $f); n=$((n+1))
  if cmp -s "$f" "$OA/results/$b"; then echo "identical $b"; else echo "DIFFERENT $b"; d=$((d+1)); fi
done
echo "files compared $n different $d"
