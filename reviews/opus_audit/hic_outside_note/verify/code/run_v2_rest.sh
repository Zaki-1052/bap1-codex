#!/bin/bash
cd /data2/codex/research/reviews/opus_audit/hic_outside_note/verify
export OMP_NUM_THREADS=3 OPENBLAS_NUM_THREADS=3
for tc in "adult mut" "P13 ctrl" "P13 mut"; do set -- $tc
  echo "$(date -u) /data2/codex/work/environments/astra/bin/python code/v2_fithic_from_cooler.py $1 $2 results fast" >> logs/v2_rest.cmd
  /data2/codex/work/environments/astra/bin/python code/v2_fithic_from_cooler.py $1 $2 results fast > logs/v2_${1}_${2}.log 2>&1
  echo "$(date -u) exit $? $1 $2" >> logs/v2_rest.cmd
done
