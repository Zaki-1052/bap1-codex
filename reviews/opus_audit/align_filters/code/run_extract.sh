#!/bin/bash
# research/reviews/opus_audit/align_filters/code/run_extract.sh
# Run extract_pairs.py over code/extract_jobs.txt (BAM OUTNAME), two jobs at a time.
cd /data2/codex/research/reviews/opus_audit/align_filters
S=/data2/codex/work/scratch/opus_audit/align_filters/frags
PY=/data2/codex/work/environments/astra/bin/python
echo "[$(date -u '+%F %T') UTC] start run_extract"
xargs -P 2 -L 1 bash -c 'if [ -s '"$S"'/$1.parquet ]; then echo "skip $1"; exit 0; fi; '"$PY"' code/extract_pairs.py "$0" '"$S"'/$1.parquet.tmp && mv '"$S"'/$1.parquet.tmp '"$S"'/$1.parquet && echo "[$(date -u "+%F %T") UTC] ok $1" || echo "[$(date -u "+%F %T") UTC] FAILED $1"' < code/extract_jobs.txt
echo "[$(date -u '+%F %T') UTC] end run_extract"
