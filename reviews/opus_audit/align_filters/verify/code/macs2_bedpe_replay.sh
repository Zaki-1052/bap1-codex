#!/bin/bash
# research/reviews/opus_audit/align_filters/verify/code/macs2_bedpe_replay.sh
# AF-5 verifier, discrepancy follow-up: my BAMPE random 90% subsamples LOSE ~26% of broad peaks, while the
# auditor's random-removal control GAINED 60%. Replay on the auditor's own inputs (read-only):
#  (a) MACS2 on the auditor's exact R10.bedpe (reproducibility of 88,385);
#  (b) MACS2 on the auditor's F0.bedpe (reproducibility of 55,408);
#  (c) MACS2 on my own seed-7 90% subsample of the auditor's F0.bedpe (format vs randomness).
set -euo pipefail
MACS=/home/ubuntu/miniconda3/envs/cleave/bin/macs2
R=/data2/codex/work/scratch/opus_audit/align_filters/recall
OD=/data2/codex/work/scratch/opus_audit/align_filters_verify/macs2; mkdir -p $OD
run() { TMPDIR=$OD $MACS callpeak -t $1 -f BEDPE -g mm --broad --broad-cutoff 0.1 --keep-dup all -n $2 --outdir $OD 2> $OD/$2.macs2.log
        awk '$1 ~ /^chr([0-9]+|X|Y)$/{n++; bp+=$3-$2} END{print "RESULT '$2' peaks_main", n, "bp", bp, "all_lines", NR}' $OD/$2_peaks.broadPeak; }
echo "[$(date -u '+%F %T UTC')] start"
run $R/MeCP2adult_S1ctrl1_R10.bedpe aud_R10_replay
run $R/MeCP2adult_S1ctrl1_F0.bedpe aud_F0_replay
awk 'BEGIN{srand(7)} rand() < 0.8965' $R/MeCP2adult_S1ctrl1_F0.bedpe > $OD/aud_F0_sub7.bedpe
echo "subsample lines $(wc -l < $OD/aud_F0_sub7.bedpe) of $(wc -l < $R/MeCP2adult_S1ctrl1_F0.bedpe)"
run $OD/aud_F0_sub7.bedpe aud_F0_sub7
echo "[$(date -u '+%F %T UTC')] end"
