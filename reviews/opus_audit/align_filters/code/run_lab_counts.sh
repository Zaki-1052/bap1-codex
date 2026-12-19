#!/bin/bash
# research/reviews/opus_audit/align_filters/code/run_lab_counts.sh MARKPREFIX  (sequential, one CPU)
# class/megabase counts (count_filters.py) for extracted lab BAM parquets whose names start with MARKPREFIX
cd /data2/codex/research/reviews/opus_audit/align_filters
F=/data2/codex/work/scratch/opus_audit/align_filters/frags
S=/data2/codex/work/scratch/opus_audit/align_filters/counts
echo "[$(date -u '+%F %T') UTC] start $1"
for p in $F/$1*.parquet; do
  lib=$(basename $p .parquet)
  if [ -s $S/classes_$lib.tsv ] && [ -s $S/qc_$lib.tsv ]; then echo "skip $lib"; continue; fi
  /data2/codex/work/environments/astra/bin/python code/count_filters.py $p $lib $S lab || echo "FAILED $lib"
done
echo "[$(date -u '+%F %T') UTC] end $1"
