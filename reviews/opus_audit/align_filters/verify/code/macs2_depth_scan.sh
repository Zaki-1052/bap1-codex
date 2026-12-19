#!/bin/bash
# research/reviews/opus_audit/align_filters/verify/code/macs2_depth_scan.sh
# AF-5 verifier: is the MeCP2-GST broad-peak count a monotone function of depth? Random subsamples
# (awk srand seed 7) of the auditor's S1ctrl1 F0 BEDPE (read-only input) at several fractions, same lab
# broad command. Also records MACS2's genome background lambda implied by depth (fragments x d / 1.87e9).
set -euo pipefail
MACS=/home/ubuntu/miniconda3/envs/cleave/bin/macs2
R=/data2/codex/work/scratch/opus_audit/align_filters/recall
OD=/data2/codex/work/scratch/opus_audit/align_filters_verify/macs2
echo "[$(date -u '+%F %T UTC')] start"
for f in $@; do
  n=aud_F0_frac$f
  awk -v p=$f 'BEGIN{srand(7)} rand() < p' $R/MeCP2adult_S1ctrl1_F0.bedpe > $OD/$n.bedpe
  TMPDIR=$OD $MACS callpeak -t $OD/$n.bedpe -f BEDPE -g mm --broad --broad-cutoff 0.1 --keep-dup all -n $n --outdir $OD 2> $OD/$n.macs2.log
  fr=$(wc -l < $OD/$n.bedpe); d=$(grep "^# d = " $OD/${n}_peaks.xls | awk '{print $4}')
  awk -v fr=$fr -v d=$d '$1 ~ /^chr([0-9]+|X|Y)$/{k++; bp+=$3-$2} END{printf "RESULT '$n' fragments %d d %d lambda_bg %.4f peaks %d bp %d\n", fr, d, fr*d/1.87e9, k, bp}' $OD/${n}_peaks.broadPeak
done
echo "[$(date -u '+%F %T UTC')] end"
