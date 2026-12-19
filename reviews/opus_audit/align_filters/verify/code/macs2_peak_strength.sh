#!/bin/bash
# research/reviews/opus_audit/align_filters/verify/code/macs2_peak_strength.sh
# AF-5 verifier: where do the extra peaks below the depth step come from? For each depth-scan MACS2 run,
# summarize peaks by -log10(pvalue) (xls column 6) and pileup (column 5): the minimum p-score and the
# number of peaks in the weakest p-score bins. A threshold step predicts a block of new peaks at one score.
D=/data2/codex/work/scratch/opus_audit/align_filters_verify/macs2
for n in aud_F0_replay aud_F0_frac0.97 aud_F0_frac0.93 aud_F0_sub7 aud_F0_frac0.85 aud_F0_frac0.80 S1_F0 S1_R90s7 S1_R85s7; do
  f=$D/${n}_peaks.xls; [ -e $f ] || continue
  awk -v n=$n 'BEGIN{FS="\t"} /^#/||/^chr\t/||NF<9{next} {k++; p=$6; q=$8; if(k==1||p<mn) mn=p; if(p<3) a++; else if(p<3.5) b++; else if(p<4) c++; if(q<1.3) w++}
    END{printf "%s\tpeaks %d\tmin_-log10p %.3f\tp<3: %d\t3-3.5: %d\t3.5-4: %d\t-log10q<1.3: %d\n", n, k, mn, a, b, c, w}' $f
done
