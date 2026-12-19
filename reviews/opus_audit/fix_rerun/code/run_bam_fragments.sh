#!/bin/bash
# research/reviews/opus_audit/fix_rerun/code/run_bam_fragments.sh
# Rebuild all 32 Opus lab-BAM fragment parquets with the fixed research/code/opus/bam_fragments.py
# into a staging folder (two jobs at a time; each job uses samtools -@ 2 + awk + python).
# Usage: bash run_bam_fragments.sh JOBS_FILE STAGING_DIR
set -euo pipefail
P=/data2/codex/work/environments/astra/bin/python
SCRIPT=/data2/codex/research/code/opus/bam_fragments.py
JOBS=$1; STAGE=$2
mkdir -p "$STAGE"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
run_one() {
  bam=$1; out=$2
  if [ -s "$STAGE/$out" ]; then echo "# $(date -u +%FT%TZ) skip existing $out"; return 0; fi
  echo "# $(date -u +%FT%TZ) start $out <- $bam"
  $P -B "$SCRIPT" "$bam" "$STAGE/$out.tmp.parquet"
  mv "$STAGE/$out.tmp.parquet" "$STAGE/$out"
  echo "# $(date -u +%FT%TZ) done $out"
}
export -f run_one; export P SCRIPT STAGE
# two at a time
xargs -P 2 -L 1 bash -c 'run_one "$0" "$1"' < "$JOBS"
echo "# $(date -u +%FT%TZ) all done"
