#!/usr/bin/env bash
# research/reviews/opus_audit/ring1b_propagation/code/junction_and_headers.sh
# (a) Look for read pairs spanning the Bap1 floxed deletion (mate in intron 5, mate in intron 12) in all eight RING1B
#     BAMs; (b) count non-proper pairs near Bap1 in each BAM (the lab BAMs appear to hold proper pairs only);
# (c) print the sample labels of the lab's RING1B deepTools matrices and the bigWig symlink targets.
S=/data2/codex/work/environments/mariner_env/bin/samtools
B=/data2/rs_256/workdir/aligned.aug10/sorted
date -u
for f in $B/sorted_260810_index_{1,2,3,4,5,6}_*RING1B*_aligned_reads.bam $B/sorted_260430_index_{9,10}_*RING1B*_aligned_reads.bam; do
  j=$($S view "$f" chr14:31253500-31254100 | awk '$7=="=" && $8>31256700 && $8<31257400 {n++} END{print n+0}')
  np=$($S view -c -F 2 "$f" chr14:31000000-32000000)
  echo "$(basename $f) junction_like_pairs=$j nonproper_pairs_chr14_31-32Mb=$np"
done
for d in /data2/rs_256/genomewide_plots/Challana/outputs/Ring1B_*; do
  f=$(ls $d/matrix_*.gz); echo "$f"; zcat "$f" | head -1 | cut -c1-400
done
ls -la /data2/rs_256/genomewide_plots/Challana/Ring1B/
date -u
