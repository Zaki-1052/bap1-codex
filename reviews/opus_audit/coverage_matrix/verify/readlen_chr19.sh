#!/bin/bash
# research/reviews/opus_audit/coverage_matrix/verify/readlen_chr19.sh
# Exact read-length profile (read 1, primary, chr19) for the three BAMs: fraction at full length
# (150-151 or 100-101 bp) and at 36 bp (= 42 - 6, the only length kseq_test would create with length=42).
ST=/data2/codex/work/environments/mariner_env/bin/samtools
echo "[$(date -u '+%F %T') UTC] start"
for b in \
  /data2/rs_256/workdir/aligned.aug10/sorted/sorted_260810_index_1_Bap1Math1_adult_ctrl_RING1B_S9_aligned_reads.bam \
  /data2/rs_256/workdir/aligned.aug10/sorted/P12/index_7_early_ctrl_1_H2AK119ub_S39_L001_aligned_reads.bam \
  /data2/rs_256/workdir/aligned.aug10/sorted/250724_index_41_Bap1_Math1_P90_ctrl1_GST-MeCP2_S47_L007_aligned_reads.bam; do
  $ST view -@2 -f 64 -F 0x904 "$b" chr19 | awk -v B="$(basename $b)" '{l=length($10); n++; if(l==150||l==151||l==100||l==101) full++; if(l==36) s36++; if(l==35) s35++; if(l==37) s37++; if(l>mx) mx=l}
    END{printf "READLEN\t%s\tn=%d\tfull_length_frac=%.4f\tlen36=%.4f\tlen35=%.4f\tlen37=%.4f\tmax=%d\n", B, n, full/n, s36/n, s35/n, s37/n, mx}'
done
echo "[$(date -u '+%F %T') UTC] done"
