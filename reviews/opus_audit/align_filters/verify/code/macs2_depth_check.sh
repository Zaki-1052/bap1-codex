#!/bin/bash
# research/reviews/opus_audit/align_filters/verify/code/macs2_depth_check.sh
# AF-5 verifier: lab MeCP2-GST broad-peak command (from the lab MACS2 log: -f BAMPE -g mm --broad
# --broad-cutoff 0.1 --keep-dup all; -B --SPMR omitted, they only add tracks) on the lab S1ctrl1 BAM, and on
# random template subsamples keeping ~90% of pairs (samtools view -s SEED.90, pair-consistent by read name),
# with seeds independent of the auditor's. Reports peaks and bp on chr1-19,X,Y.
# Usage: macs2_depth_check.sh TAG [SEED [FRACTION_DIGITS]]   (no SEED = full BAM; FRACTION_DIGITS default 90 = 0.90)
set -euo pipefail
SAM=/data2/codex/work/environments/mariner_env/bin/samtools
MACS=/home/ubuntu/miniconda3/envs/cleave/bin/macs2
BAM=/data2/rs_256/workdir/aligned.aug10/sorted/250917_index_1_Bap1_Math1_adult_ctrl1_GST-MeCP2_S1_L005_aligned_reads.bam
OD=/data2/codex/work/scratch/opus_audit/align_filters_verify/macs2; mkdir -p $OD
tag=$1; seed=${2:-}; frac=${3:-90}
echo "[$(date -u '+%F %T UTC')] start $tag seed=${seed:-none}"
if [ -n "$seed" ]; then
  in=$OD/S1_$tag.bam
  $SAM view -b -s ${seed}.${frac} -o $in $BAM
else
  in=$BAM
fi
TMPDIR=$OD $MACS callpeak -t $in -f BAMPE -g mm --broad --broad-cutoff 0.1 --keep-dup all -n S1_$tag --outdir $OD 2> $OD/S1_$tag.macs2.log
grep -E "total fragments in treatment|Command line" $OD/S1_$tag.macs2.log
awk '$1 ~ /^chr([0-9]+|X|Y)$/{n++; bp+=$3-$2} END{print "RESULT '$tag' peaks_main", n, "bp", bp}' $OD/S1_${tag}_peaks.broadPeak
echo "[$(date -u '+%F %T UTC')] end $tag"
