#!/bin/bash
# research/reviews/opus_audit/snp_blocks/code/sex_idxstats.sh
# samtools idxstats summary for every coordinate-sorted (indexed) BAM in results/libraries.tsv: autosomal,
# chrX and chrY record counts (all records, no filters). Used for Cre-per-million normalization and a
# rough sex indication. Usage: bash sex_idxstats.sh <libraries.tsv> > sex_idxstats.tsv
S=/data2/codex/work/environments/mariner_env/bin/samtools
echo -e "lib\tautosomal_reads\tchrX_reads\tchrY_reads\tY_per_auto\tX_per_auto"
tail -n +2 $1 | awk -F'\t' '$5=="True"{print $1"\t"$7}' | while IFS=$'\t' read lib bam; do
  $S idxstats $bam | awk -v l=$lib '{t[$1]=$3} END{a=0; for(k in t) if(k ~ /^chr[0-9]+$/) a+=t[k]; printf "%s\t%d\t%d\t%d\t%.3e\t%.4f\n", l, a, t["chrX"], t["chrY"], t["chrY"]/a, t["chrX"]/a}'
done
