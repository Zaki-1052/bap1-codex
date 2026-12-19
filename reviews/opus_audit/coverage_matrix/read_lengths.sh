#!/bin/bash
# research/reviews/opus_audit/coverage_matrix/read_lengths.sh
# Read-length and MAPQ profile of the a 0.2% random subsample of first-in-pair records of lab CUT&RUN BAMs named in DiffBind sheets (read only).
ST=/data2/codex/work/environments/mariner_env/bin/samtools
echo "[$(date -u '+%F %T') UTC] start"
for b in \
  /data2/rs_256/workdir/aligned.aug10/sorted/sorted_260810_index_1_Bap1Math1_adult_ctrl_RING1B_S9_aligned_reads.bam \
  $(awk -F, 'NR==2{print $5}' /data2/rs_256/workdir/DPA/samplesheets/P12_K119ubsamples_instance.csv | tr -d '\r') \
  $(awk -F, 'NR==2{print $5}' /data2/rs_256/workdir/DPA/samplesheets/MeCP2_adult_Fall2025.csv | tr -d '\r'); do
  echo "BAM $b"
  $ST view -@2 -s 7.002 -f 64 "$b" 2>/dev/null | awk '{l=length($10); L[l]++; if($5<10)lo++; n++; if($9>0){t=$9; if(t>500)big++; if(t<120)small++; pos++}} END{for(k in L) if(L[k]>n*0.01) printf "  readlen %s: %.3f\n", k, L[k]/n; printf "  MAPQ<10 fraction %.4f; positive-TLEN records %d, TLEN>500 %d, TLEN<120 %d\n", lo/n, pos, big, small}'
done
echo "[$(date -u '+%F %T') UTC] done"
