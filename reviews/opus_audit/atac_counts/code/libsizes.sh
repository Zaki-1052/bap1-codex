#!/bin/bash
# research/reviews/opus_audit/atac_counts/code/libsizes.sh
# DiffBind 3.16 library size (DBA_LIBSIZE_FULL) is Rsamtools::countBam(mapqFilter=15)$records / 2 for paired data,
# i.e. every read with MAPQ >= 15 anywhere in the BAM (all chromosomes, chrM included).
# Count that quantity, plus its chrM and autosomal parts, in the 251126 lab realignments (read-only).
set -euo pipefail
ST=/data2/codex/work/environments/mariner_env/bin/samtools
OUT=$(dirname "$0")/../results/libsizes.tsv
echo -e "library\tbam\treads_q15_all\treads_q15_chrM\treads_q15_chrX\treads_q15_chrY\treads_q15_proper_all" > "$OUT"
for g in ctrl mut; do
  d=/data/rs_256/atac_workdir/aligned.aug10/251126_ATAC_adult; [ $g = mut ] && d=${d}_mutant
  for i in 1 2 3 4 5 6; do
    b=$d/sorted_ATAC${g}${i}_aligned_reads.bam
    all=$($ST view -@ 2 -c -q 15 "$b")
    m=$($ST view -@ 2 -c -q 15 "$b" chrM)
    x=$($ST view -@ 2 -c -q 15 "$b" chrX)
    y=$($ST view -@ 2 -c -q 15 "$b" chrY)
    p=$($ST view -@ 2 -c -q 15 -f 2 "$b")
    echo -e "ATAC${g}${i}\t$b\t$all\t$m\t$x\t$y\t$p" >> "$OUT"
    echo "$(date -u +%FT%TZ) done ATAC${g}${i}"
  done
done
