#!/bin/bash
# research/reviews/opus_audit/snp_blocks/verify/code/sort_sub.sh
# Coordinate-sort and index the 24 subsampled (unsorted) spike-pipeline BAMs into verifier scratch.
set -euo pipefail
S=/data2/codex/work/environments/mariner_env/bin/samtools
O=/data2/codex/work/scratch/opus_audit/snp_blocks_verify/subsorted
for b in /data2/codex/work/scratch/opus/spike/bam/*.mouse_sub.bam; do
  n=$(basename $b .mouse_sub.bam)
  [ -s $O/$n.bam.bai ] && continue
  $S sort -@ 2 -m 1500M -T $O/tmp_$n -o $O/$n.bam $b
  $S index $O/$n.bam
  echo "$(date -u +%FT%TZ) $n sorted $($S view -c $O/$n.bam)"
done
echo "$(date -u +%FT%TZ) all sorted"
