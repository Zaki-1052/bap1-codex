#!/usr/bin/env bash
# /data2/codex/research/reviews/opus_audit/atac_counts/verify/code/v20_consensus_rule.sh
# AC4: independent bedtools rebuild of mariner_hi-c/peaks/atac_seq/consensus_all_combined.bed from the
# 10 files in atac_seq/raw (generate_consensus.sh rule: per genotype, >=2 files, merge; union of
# genotypes; no width filter), and characterisation of the 2,807 consensus regions absent from the
# 75,867-row DiffBind table.
set -euo pipefail
BT=/data2/codex/work/environments/mariner_env/bin/bedtools
P=/data2/rs_256/hic/cool/mariner_hi-c/peaks/atac_seq
S=/data2/codex/work/scratch/opus_audit/atac_counts_verify/rule; mkdir -p $S
echo "STANDARD_CHROMS line in lab script:"; grep -n "STANDARD_CHROMS=" $P/generate_consensus.sh
CT=(); MT=()
for f in $P/raw/*.bed; do b=$(basename $f); o=$S/${b%.bed}.s.bed
  grep -E '^chr([0-9]+|X|Y)\b' $f | cut -f1-3 | sort -k1,1 -k2,2n > $o
  case $b in *Ctr*) CT+=($o);; *[mM]ut*) MT+=($o);; esac; done
echo "control files ${#CT[@]}, mutant files ${#MT[@]}"
$BT multiinter -i "${CT[@]}" | awk '$4>=2' | cut -f1-3 | $BT merge -i - > $S/ctrl.bed
$BT multiinter -i "${MT[@]}" | awk '$4>=2' | cut -f1-3 | $BT merge -i - > $S/mut.bed
cat $S/ctrl.bed $S/mut.bed | sort -k1,1 -k2,2n | $BT merge -i - > $S/union.bed
echo "rebuild: ctrl $(wc -l < $S/ctrl.bed), mut $(wc -l < $S/mut.bed), union $(wc -l < $S/union.bed)"
echo "identical to lab consensus_all_combined.bed: $(comm -12 <(awk '{print $1":"$2"-"$3}' $S/union.bed|sort) <(cut -f1-3 $P/consensus_all_combined.bed|awk '{print $1":"$2"-"$3}'|sort) | wc -l) of $(wc -l < $P/consensus_all_combined.bed)"
T=/data2/rs_256/hic/cool/mariner_hi-c/peaks/diffbind/ATAC_allATAC_diffbind_results_summit_appended_ap.txt
awk 'NR>1{print $4":"$5"-"$6}' $T | sort > $S/table_keys.txt
awk '{print $1":"$2"-"$3}' $P/consensus_all_combined.bed | sort > $S/cons_keys.txt
comm -23 $S/cons_keys.txt $S/table_keys.txt > $S/dropped.txt
echo "consensus regions absent from the DiffBind table: $(wc -l < $S/dropped.txt)"
echo "  by chromosome (top):"; cut -d: -f1 $S/dropped.txt | sort | uniq -c | sort -k1,1nr | head -6
echo "  width summary of dropped regions:"; awk -F'[:-]' '{print $3-$2}' $S/dropped.txt | sort -n | awk '{a[NR]=$1} END{print "   n",NR,"min",a[1],"median",a[int(NR/2)+1],"max",a[NR]}'
echo "  dropped regions overlapping the lab 254-interval blacklist:"
tr ':-' '\t\t' < $S/dropped.txt | sort -k1,1 -k2,2n > $S/dropped.bed
$BT intersect -u -a $S/dropped.bed -b /data2/rs_256/workdir/Func_annotation_v2/250123blacklist.bed | wc -l
