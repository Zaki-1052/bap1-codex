#!/bin/bash
# research/reviews/opus_audit/snp_blocks/code/run_counts.sh
# Run count_alleles.py over every library in results/libraries.tsv, 6 at a time (largest BAMs first).
# Outputs: work/scratch/opus_audit/snp_blocks/counts/<lib>.npz ; per-library logs in logs/counts/.
set -uo pipefail
R=/data2/codex/research/reviews/opus_audit/snp_blocks
W=/data2/codex/work/scratch/opus_audit/snp_blocks
P=/data2/codex/work/environments/astra/bin/python
mkdir -p $W/counts $R/logs/counts
export R W P
echo "$(date -u +%FT%TZ) start"
tail -n +2 $R/results/libraries.tsv | sort -t$'\t' -k13,13nr | awk -F'\t' '{print $1"\t"$7"\t"$5}' | \
  xargs -P ${NPROC:-6} -L 1 bash -c '
    lib=$0; bam=$1; srt=$2
    [ -s $W/counts/$lib.npz ] && { echo "$(date -u +%FT%TZ) $lib exists"; exit 0; }
    flag=""; [ "$srt" = "False" ] && flag="--unsorted"
    $P -I $R/code/count_alleles.py --sites $W/sites.npz --bam $bam --out $W/counts/$lib.partial.npz $flag > $R/logs/counts/$lib.log 2>&1 \
      && mv $W/counts/$lib.partial.npz $W/counts/$lib.npz && echo "$(date -u +%FT%TZ) $lib done" || echo "$(date -u +%FT%TZ) $lib FAILED"'
echo "$(date -u +%FT%TZ) all done"
