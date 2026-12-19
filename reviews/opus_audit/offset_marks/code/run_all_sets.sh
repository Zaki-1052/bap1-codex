#!/bin/bash
# research/reviews/opus_audit/offset_marks/code/run_all_sets.sh
# Runs audit_sets.py on all sets in three single-threaded worker groups (machine shared; <=4 threads total).
set -euo pipefail
cd /data2/codex/research/reviews/opus_audit/offset_marks
PY=/data2/codex/work/environments/astra/bin/python
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
ARGS="--sets results/sets.tsv --readable /data2/codex/work/scratch/opus_audit/offset_marks/readable_50bp.npz --outdir results/sets"
G1="adult_k36me2 adult_k36me3 adult_ub adult_zac P12_ac P12_me3 adult_k4 P12_k4 adult_k27me1"
G2="adult_zub adult_z P13_gst adult_gst_250917 early_z P12_ub adult_ctcf adult_gst_260404"
G3="early_zac early_zub adult_atac P12_gst extra_EZH2_260430 extra_EZH2_260522 extra_H3K4me3pAG_260404 extra_JARID2_260430 extra_JARID2_260522 extra_RING1B_260430 extra_RING1B_260522 extra_SUZ12_260430 extra_SUZ12_260522 adult_ac adult_me3 adult_gst_250724"
i=0
for G in "$G1" "$G2" "$G3"; do
  i=$((i+1))
  ( echo "$(date -u +%FT%TZ) $PY code/audit_sets.py $ARGS $G"; $PY code/audit_sets.py $ARGS $G; echo "$(date -u +%FT%TZ) exit $?" ) > logs/audit_group$i.log 2>&1 &
done
wait
echo "$(date -u +%FT%TZ) all groups done"
