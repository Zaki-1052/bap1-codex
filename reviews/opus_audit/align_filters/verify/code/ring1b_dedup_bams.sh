#!/bin/bash
# research/reviews/opus_audit/align_filters/verify/code/ring1b_dedup_bams.sh
# AF-3 verifier: build pair-aware deduplicated copies of the six 260810 RING1B lab BAMs (samtools markdup -r,
# an implementation independent of the auditor's (chrom,left,span) collapse) in scratch, same basenames,
# so the real-DiffBind harness can count them with the lab's dba.count(summits=TRUE).
# Usage: ring1b_dedup_bams.sh BAM OUTDIR   (one BAM per call; one thread)
set -euo pipefail
SAM=/data2/codex/work/environments/mariner_env/bin/samtools
in=$1; od=$2; b=$(basename $in); tmp=$od/tmp_${b%.bam}; mkdir -p $tmp
echo "[$(date -u '+%F %T UTC')] start $b"
$SAM collate -O -u -T $tmp/col $in \
 | $SAM fixmate -m -u - - \
 | $SAM sort -u -m 1500M -T $tmp/srt - \
 | $SAM markdup -r -s -f $od/${b%.bam}.markdup_stats.txt -T $tmp/md - $od/$b
$SAM index $od/$b
echo "[$(date -u '+%F %T UTC')] in  records: $($SAM view -c -F 2304 $in)"
echo "[$(date -u '+%F %T UTC')] out records: $($SAM view -c -F 2304 $od/$b)"
echo "[$(date -u '+%F %T UTC')] end $b"
