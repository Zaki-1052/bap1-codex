#!/bin/bash
# research/reviews/opus_audit/align_filters/verify/code/af4_s48_checks.sh
# AF-4 independent check: is the adult MeCP2-GST S48mut1 BAM unfiltered (unmapped / non-proper records)?
# idxstats (unmapped column) and @PG header lines for S48 vs S47; counts at MAPQ>=15 with and without -f 2.
set -euo pipefail
SAM=/data2/codex/work/environments/mariner_env/bin/samtools
D=/data2/rs_256/workdir/aligned.aug10/sorted
S47=$D/250724_index_41_Bap1_Math1_P90_ctrl1_GST-MeCP2_S47_L007_aligned_reads.bam
S48=$D/250724_index_42_Bap1_Math1_P90_mut1_GST-MeCP2_S48_L007_aligned_reads.bam
echo "[$(date -u '+%F %T UTC')] start"
for b in $S47 $S48; do
  echo "== $(basename $b)"
  $SAM idxstats $b | awk '{m+=$3; u+=$4} END{print "idxstats mapped", m, "unmapped(placed+unplaced)", u}'
  $SAM view -H $b | grep '^@PG' | cut -c1-300
done
echo "[$(date -u '+%F %T UTC')] counts (one thread each)"
for b in $S47 $S48; do
  a=$($SAM view -c -q 15 -F 2308 $b)          # primary mapped reads MAPQ>=15 (any pairing)
  p=$($SAM view -c -q 15 -f 2 -F 2308 $b)     # proper-pair reads MAPQ>=15
  echo "$(basename $b) reads_q15_any=$a reads_q15_proper=$p halves: $((a/2)) $((p/2))"
done
echo "[$(date -u '+%F %T UTC')] end"
