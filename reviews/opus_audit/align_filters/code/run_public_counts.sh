#!/bin/bash
# research/reviews/opus_audit/align_filters/code/run_public_counts.sh  (sequential, one CPU)
cd /data2/codex/research/reviews/opus_audit/align_filters
S=/data2/codex/work/scratch/opus_audit/align_filters/counts
echo "[$(date -u '+%F %T') UTC] start"
while read p lib kind; do
  if [ -s $S/classes_$lib.tsv ] && [ -s $S/qc_$lib.tsv ]; then echo "skip $lib"; continue; fi
  /data2/codex/work/environments/astra/bin/python code/count_filters.py $p $lib $S $kind || echo "FAILED $lib"
done < code/public_count_jobs.txt
echo "[$(date -u '+%F %T') UTC] end"
