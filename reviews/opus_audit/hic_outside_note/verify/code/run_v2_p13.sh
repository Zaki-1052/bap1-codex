#!/bin/bash
# verify/code/run_v2_p13.sh: P13 recomputes, memory-lean v2, 'fast' = bounds [0.5,2] and K=0 only
# (attempt 1 killed at 13.7 GB; attempt 2 failed on a misplaced 'del' after the bounds loop, fixed)
cd /data2/codex/research/reviews/opus_audit/hic_outside_note/verify
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
for c in ctrl mut; do
  echo "$(date -u) /data2/codex/work/environments/astra/bin/python code/v2_fithic_from_cooler.py P13 $c results fast" >> logs/v2_rest.cmd
  /data2/codex/work/environments/astra/bin/python code/v2_fithic_from_cooler.py P13 $c results fast > logs/v2_P13_${c}.log 2>&1
  rc=$?
  echo "$(date -u) exit $rc P13 $c" >> logs/v2_rest.cmd
done
