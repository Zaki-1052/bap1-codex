#!/usr/bin/env bash
# /data2/codex/research/reviews/opus_audit/atac_counts/verify/code/v6b_idxstats.sh
# Library sizes (all mapped reads, all contigs) and chrM mapped reads per BAM from samtools idxstats
# (executed inline at 21:15 UTC; output results/idxstats_mapped.tsv).
( echo -e "library\tmapped\tchrM_mapped\tbam"; for g in ctrl mut; do d=/data/rs_256/atac_workdir/aligned.aug10/251126_ATAC_adult; [ $g = mut ] && d=${d}_mutant; for i in 1 2 3 4 5 6; do b=$d/sorted_ATAC${g}${i}_aligned_reads.bam; /data2/codex/work/environments/mariner_env/bin/samtools idxstats $b | awk -v l=ATAC${g}${i} -v b=$b '{m+=$3; if($1=="chrM") c=$3} END{print l"\t"m"\t"c"\t"b}'; done; done )
