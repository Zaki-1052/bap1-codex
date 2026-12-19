#!/bin/bash
# research/reviews/opus_audit/gst_scale/code/run_deseq.sh
# Runs deseq_scales.R for one job list file (lines: set scale design). Uses the lab 'diffbind' conda env
# read-only (DESeq2 1.x from DiffBind 3.16's environment); R temp files go to scratch.
export TMPDIR=/data2/codex/work/scratch/opus_audit/gst_scale/Rtmp
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
D=/data2/codex/research/reviews/opus_audit/gst_scale
while read set scale design; do
  echo "JOB $set $scale $design START $(date -u +%FT%TZ)"
  conda run --prefix /home/ubuntu/miniconda3/envs/diffbind Rscript $D/code/deseq_scales.R $set $scale $design $D/results/deseq /data2/codex/work/scratch/opus_audit/gst_scale
  echo "JOB $set $scale $design EXIT $? $(date -u +%FT%TZ)"
done < "$1"
