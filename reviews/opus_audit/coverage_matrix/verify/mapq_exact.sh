#!/bin/bash
# research/reviews/opus_audit/coverage_matrix/verify/mapq_exact.sh
# Exact (not subsampled) MAPQ<10 fraction and fragment-length range on whole chromosome 19 for the
# three lab BAMs the auditor subsampled, plus whether any read carries the duplicate flag (0x400).
# Counts all mapped primary records (-F 0x904). Read only.
ST=/data2/codex/work/environments/mariner_env/bin/samtools
echo "[$(date -u '+%F %T') UTC] start"
for b in \
  /data2/rs_256/workdir/aligned.aug10/sorted/sorted_260810_index_1_Bap1Math1_adult_ctrl_RING1B_S9_aligned_reads.bam \
  /data2/rs_256/workdir/aligned.aug10/sorted/P12/index_7_early_ctrl_1_H2AK119ub_S39_L001_aligned_reads.bam \
  /data2/rs_256/workdir/aligned.aug10/sorted/250724_index_41_Bap1_Math1_P90_ctrl1_GST-MeCP2_S47_L007_aligned_reads.bam; do
  tot=$($ST view -@2 -c -F 0x904 "$b" chr19)
  hi=$($ST view -@2 -c -F 0x904 -q 10 "$b" chr19)
  dup=$($ST view -@2 -c -f 0x400 "$b" chr19)
  nonpp=$($ST view -@2 -c -F 0x906 "$b" chr19)
  tl=$($ST view -@2 -F 0x904 -f 64 "$b" chr19 | awk '{t=$9<0?-$9:$9; if(t>max)max=t; if(t>500)big++; n++} END{printf "read1=%d maxTLEN=%d TLEN>500=%d", n, max, big+0}')
  echo "MAPQ_EXACT	$(basename $b)	chr19_primary=$tot	MAPQ>=10=$hi	MAPQ<10_frac=$(awk -v t=$tot -v h=$hi 'BEGIN{printf "%.4f", (t-h)/t}')	dupflag=$dup	not_proper_pair=$nonpp	$tl"
done
echo "[$(date -u '+%F %T') UTC] done"
