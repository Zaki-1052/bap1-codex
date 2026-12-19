#!/bin/bash
# research/reviews/opus_audit/me3_matching/verify/code/v_count_all.sh
# Count all verification libraries, 4 at a time (xargs -P 4), one thread each.
PY=/data2/codex/work/environments/astra/bin/python
HERE=/data2/codex/research/reviews/opus_audit/me3_matching/verify
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
date -u +%FT%TZ
cat /data2/codex/work/scratch/opus_audit/me3_matching_verify/libs.txt | xargs -P 4 -L 1 bash -c '$0 '"$HERE"'/code/v_units_counts.py count "$1" "$2"' $PY
echo "exit $?"
date -u +%FT%TZ
