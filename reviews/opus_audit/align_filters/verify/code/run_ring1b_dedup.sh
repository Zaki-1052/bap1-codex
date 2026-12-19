#!/bin/bash
# research/reviews/opus_audit/align_filters/verify/code/run_ring1b_dedup.sh
# Runs ring1b_dedup_bams.sh serially over the six 260810 RING1B BAMs of Ring1B_instance_3rep.csv.
V=/data2/codex/research/reviews/opus_audit/align_filters/verify
OD=/data2/codex/work/scratch/opus_audit/align_filters_verify/ring1b_dedup
for i in 1 2 3 4 5 6; do
  b=$(ls /data2/rs_256/workdir/aligned.aug10/sorted/sorted_260810_index_${i}_Bap1Math1_adult_*_RING1B_S*_aligned_reads.bam)
  bash $V/code/ring1b_dedup_bams.sh $b $OD || { echo "FAILED $b"; exit 1; }
done
echo "[$(date -u '+%F %T UTC')] all done"
