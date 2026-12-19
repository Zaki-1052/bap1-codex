#!/bin/bash
# research/reviews/opus_audit/coverage_matrix/verify/mapq_genome.sh
# Exact whole-BAM MAPQ<10 fraction among read-1 primary records (-f 64 -F 0x904), split into
# autosomes chr1-19, chrX/Y, chrM and other contigs, for the three BAMs the auditor subsampled.
# Read only.
ST=/data2/codex/work/environments/mariner_env/bin/samtools
echo "[$(date -u '+%F %T') UTC] start"
for b in \
  /data2/rs_256/workdir/aligned.aug10/sorted/sorted_260810_index_1_Bap1Math1_adult_ctrl_RING1B_S9_aligned_reads.bam \
  /data2/rs_256/workdir/aligned.aug10/sorted/P12/index_7_early_ctrl_1_H2AK119ub_S39_L001_aligned_reads.bam \
  /data2/rs_256/workdir/aligned.aug10/sorted/250724_index_41_Bap1_Math1_P90_ctrl1_GST-MeCP2_S47_L007_aligned_reads.bam; do
  $ST view -@2 -f 64 -F 0x904 "$b" | awk -v B="$(basename $b)" '
    { c=$3; if (c ~ /^chr([0-9]+)$/) k="auto"; else if (c=="chrX"||c=="chrY") k="XY"; else if (c=="chrM") k="M"; else k="other";
      n[k]++; N++; if ($5<10) {lo[k]++; LO++} }
    END { printf "MAPQ_GENOME\t%s\tall=%d\tMAPQ<10=%.4f", B, N, LO/N;
          for (k in n) printf "\t%s:n=%d,frac_of_reads=%.4f,MAPQ<10=%.4f", k, n[k], n[k]/N, lo[k]/n[k]; printf "\n" }'
done
echo "[$(date -u '+%F %T') UTC] done"
