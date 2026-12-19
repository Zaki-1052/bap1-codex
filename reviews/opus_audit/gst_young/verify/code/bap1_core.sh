#!/usr/bin/env bash
# research/reviews/opus_audit/gst_young/verify/code/bap1_core.sh
# Independent check of the Bap1 deletion in the GST libraries (supports the GY1 interpretation; auditor's GY6).
# Different convention from the auditor (fragment midpoints from the HDF5 store): samtools indexed counts of
# read-1 alignments of proper pairs, MAPQ >= 30, overlapping the floxed exon 6-12 core or the two 10 kb flanks
# (settle_ctrl3 coordinates, converted to 1-based closed). Output TSV to stdout.
set -euo pipefail
ST=/home/ubuntu/miniconda3/envs/cleave/bin/samtools
CORE="chr14:31254033-31256791"
FL1="chr14:31243401-31253400"
FL2="chr14:31257401-31267400"
echo -e "bam\tcore\tflank"
for b in /data2/rs_256/workdir/aligned.aug10/sorted/2*_Bap1_Math1_*_GST-MeCP2_*_aligned_reads.bam; do
  c=$($ST view -c -f 66 -F 3852 -q 30 "$b" "$CORE")
  f=$($ST view -c -f 66 -F 3852 -q 30 "$b" "$FL1" "$FL2")
  echo -e "$(basename $b)\t$c\t$f"
done
