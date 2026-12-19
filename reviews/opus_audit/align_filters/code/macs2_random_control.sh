#!/bin/bash
# research/reviews/opus_audit/align_filters/code/macs2_random_control.sh
# Control for the MeCP2-GST broad-peak response to MAPQ filtering: remove the same NUMBER of
# fragments as the Q10 filter removes, but at random (seed 1), and re-call broad peaks.
# If peak counts rise as with Q10, the response is a depth effect; if not, it is specific to
# removing the low-MAPQ (mostly quiet-chromatin background) fragments.
set -euo pipefail
LIB=MeCP2adult_S1ctrl1
R=/data2/codex/work/scratch/opus_audit/align_filters/recall
cd $R
N0=$(wc -l < ${LIB}_F0.frag.bed); N10=$(wc -l < ${LIB}_Q10.frag.bed)
echo "[$(date -u '+%F %T') UTC] F0 fragments $N0, Q10 fragments $N10; keeping $N10 random F0 fragments (seed 1)"
/data2/codex/work/environments/astra/bin/python -I - ${LIB}_F0.frag.bed $N10 ${LIB}_R10.bedpe <<'PY'
import sys, numpy as np, pandas as pd
d = pd.read_csv(sys.argv[1], sep="\t", header=None)
keep = np.sort(np.random.default_rng(1).choice(len(d), int(sys.argv[2]), replace=False))
d.iloc[keep].to_csv(sys.argv[3], sep="\t", header=False, index=False)
PY
/home/ubuntu/miniconda3/envs/cleave/bin/macs2 callpeak -t ${LIB}_R10.bedpe -f BEDPE -g mm --broad --broad-cutoff 0.1 --keep-dup all -n ${LIB}_R10.macs2broad --outdir $R 2> ${LIB}_R10.macs2broad.log
echo "random-removal broad peaks $(wc -l < ${LIB}_R10.macs2broad_peaks.broadPeak); F0 $(wc -l < ${LIB}_F0.macs2broad_peaks.broadPeak); Q10 $(wc -l < ${LIB}_Q10.macs2broad_peaks.broadPeak)"
for s in F0 Q10 R10; do echo "$s: $(grep -E 'total fragments in treatment|fragment size|lambda' ${LIB}_${s}.macs2broad.log | head -3 | sed 's/.*: //' | tr '\n' ' ')"; done
echo "[$(date -u '+%F %T') UTC] end"
