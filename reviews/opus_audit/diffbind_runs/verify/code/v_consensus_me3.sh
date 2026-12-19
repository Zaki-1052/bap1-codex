#!/usr/bin/env bash
# research/reviews/opus_audit/diffbind_runs/verify/code/v_consensus_me3.sh
# Rebuild the adult H3K27me3 Methods consensus (multiinter >=2 per condition, merge,
# union) from the 4 v 4 SEACR files, with and without the 150 bp filter, and compare
# with the regions of the adult full-peak DiffBind table. Writes only to $S.
set -euo pipefail
S=$1; B=/data2/codex/work/environments/mariner_env/bin
SHEET=/data2/rs_256/workdir/DPA/samplesheets/K27me3samples_instance.csv
for cond in ctrl mut; do
  files=$(tr -d '\r\357\273\277' < $SHEET | awk -F, -v c=$cond 'NR>1 && $3==c {print $6}')
  sorted=""; i=0
  for f in $files; do i=$((i+1)); sort -k1,1 -k2,2n "$f" | cut -f1-3 > $S/$cond.$i.bed; sorted="$sorted $S/$cond.$i.bed"; done
  $B/bedtools multiinter -i $sorted | awk 'BEGIN{OFS="\t"} $4>=2 {print $1,$2,$3}' | sort -k1,1 -k2,2n | $B/bedtools merge -i - > $S/$cond.merged.bed
  awk 'BEGIN{OFS="\t"} ($3-$2)>=150' $S/$cond.merged.bed > $S/$cond.merged150.bed
done
cat $S/ctrl.merged.bed $S/mut.merged.bed | sort -k1,1 -k2,2n | $B/bedtools merge -i - > $S/union_nofilter.bed
cat $S/ctrl.merged150.bed $S/mut.merged150.bed | sort -k1,1 -k2,2n | $B/bedtools merge -i - > $S/union_150.bed
tail -n +2 /data2/rs_256/hic/cool/mariner_hi-c/peaks/diffbind/K27me3_diffbind_results_summit_appended_ap.txt | awk 'BEGIN{OFS="\t"}{print $4,$5,$6}' | sort -k1,1 -k2,2n -u > $S/table_regions.bed
for u in union_nofilter union_150; do
  n=$(wc -l < $S/$u.bed); m=$(sort -u $S/$u.bed | comm -12 - <(sort -u $S/table_regions.bed) | wc -l)
  echo "$u: rebuilt $n regions; exact (chr,start,end) matches to table: $m of $(wc -l < $S/table_regions.bed)"
done
echo "table regions with BED length (end-start) <150: $(awk '($3-$2)<150' $S/table_regions.bed | wc -l)"
echo "rebuilt nofilter regions <150: $(awk '($3-$2)<150' $S/union_nofilter.bed | wc -l)"
