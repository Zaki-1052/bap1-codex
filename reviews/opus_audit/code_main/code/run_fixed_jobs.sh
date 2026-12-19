#!/bin/bash
# research/reviews/opus_audit/code_main/code/run_fixed_jobs.sh
# Rebuild all 32 Opus BAM-derived fragment files with the corrected extractor, sequentially (<=4 threads).
set -euo pipefail
P=/data2/codex/work/environments/astra/bin/python
F=/data2/codex/work/scratch/opus_audit/code_main/fragments_fixed
D=/data2/codex/research/reviews/opus_audit/code_main
while read -r bam out; do
  if [ -s "$F/$out" ]; then echo "# skip existing $out"; continue; fi
  echo "# $(date -u +%FT%TZ) start $out"
  $P -B $D/code/bam_fragments_fixed.py "$bam" "$F/$out.tmp.parquet"
  mv "$F/$out.tmp.parquet" "$F/$out"
done < $D/code/fixed_jobs.txt
echo "# $(date -u +%FT%TZ) all done"
