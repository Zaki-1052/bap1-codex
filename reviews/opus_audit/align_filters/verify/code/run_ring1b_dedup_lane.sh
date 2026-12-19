#!/bin/bash
# research/reviews/opus_audit/align_filters/verify/code/run_ring1b_dedup_lane.sh
# Parallel lane of run_ring1b_dedup.sh: dedup the listed 260810 RING1B indices serially, optionally after
# waiting for a PID (one of my own) to exit. Usage: run_ring1b_dedup_lane.sh "3 4" [WAITPID]
V=/data2/codex/research/reviews/opus_audit/align_filters/verify
OD=/data2/codex/work/scratch/opus_audit/align_filters_verify/ring1b_dedup
if [ -n "${2:-}" ]; then while kill -0 $2 2>/dev/null; do sleep 15; done; fi
for i in $1; do
  b=$(ls /data2/rs_256/workdir/aligned.aug10/sorted/sorted_260810_index_${i}_Bap1Math1_adult_*_RING1B_S*_aligned_reads.bam)
  bash $V/code/ring1b_dedup_bams.sh $b $OD || { echo "FAILED $b"; exit 1; }
done
echo "[$(date -u '+%F %T UTC')] lane '$1' done"
