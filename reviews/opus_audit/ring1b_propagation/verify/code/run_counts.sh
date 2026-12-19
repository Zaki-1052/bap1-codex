#!/bin/bash
# research/reviews/opus_audit/ring1b_propagation/verify/code/run_counts.sh
# Recount the eight RING1B BAMs at the lab 3rep peaks and the Bap1 core (4 parallel jobs).
cd /data2/codex/research/reviews/opus_audit/ring1b_propagation/verify
P=/data2/codex/work/environments/astra/bin/python
D=/data2/rs_256/workdir/aligned.aug10/sorted
OUT=/data2/codex/work/scratch/opus_audit/ring1b_propagation_verify/counts
printf "%s\n"  "ctrl1 $D/sorted_260810_index_1_Bap1Math1_adult_ctrl_RING1B_S9_aligned_reads.bam"  "mut1 $D/sorted_260810_index_2_Bap1Math1_adult_mut_RING1B_S10_aligned_reads.bam"  "ctrl2 $D/sorted_260810_index_3_Bap1Math1_adult_ctrl_RING1B_S11_aligned_reads.bam"  "mut2 $D/sorted_260810_index_4_Bap1Math1_adult_mut_RING1B_S12_aligned_reads.bam"  "ctrl3 $D/sorted_260810_index_5_Bap1Math1_adult_ctrl_RING1B_S13_aligned_reads.bam"  "mut3 $D/sorted_260810_index_6_Bap1Math1_adult_mut_RING1B_S14_aligned_reads.bam"  "ctrl4 $D/sorted_260430_index_9_Bap1Math1_adult_ctrl_RING1B_S39_L002_aligned_reads.bam"  "mut4 $D/sorted_260430_index_10_Bap1Math1_adult_mut_RING1B_S40_L002_aligned_reads.bam"  | xargs -P 4 -L 1 bash -c '$0 code/count_peaks_bam.py $1 $2 '"$OUT"' ' $P
