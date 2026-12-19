#!/bin/bash
# research/reviews/opus_audit/snp_blocks/code/bap1_atac_coverage.sh
# ATAC read support for the Bap1 floxed segment (exons 6-12; deleted region between exon 5 end 31,253,575 and
# exon 13 start 31,257,288, from Astra's bap1_exon_coverage.tsv; RNA junction 5->13 marks the deletion).
# Counts proper-pair MAPQ>=30 reads (records) inside the deleted segment (31,253,700-31,257,150) and in
# flanking Bap1/neighbour sequence (31,249,000-31,253,450 and 31,257,400-31,261,000); ratio per library.
S=/data2/codex/work/environments/mariner_env/bin/samtools
echo -e "lib\tdeleted_segment_reads\tflank_reads\tratio"
tail -n +2 $1 | awk -F'\t' '$2=="ATAC"{print $1"\t"$7}' | while IFS=$'\t' read lib bam; do
  d=$($S view -c -q 30 -f 2 $bam chr14:31253700-31257150)
  f=$($S view -c -q 30 -f 2 $bam chr14:31249000-31253450 chr14:31257400-31261000)
  echo -e "$lib\t$d\t$f\t$(awk -v a=$d -v b=$f 'BEGIN{printf "%.4f", a/b}')"
done
