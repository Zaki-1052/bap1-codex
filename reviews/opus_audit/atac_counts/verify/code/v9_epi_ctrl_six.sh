#!/usr/bin/env bash
# /data2/codex/research/reviews/opus_audit/atac_counts/verify/code/v9_epi_ctrl_six.sh
# AC4 follow-up: rebuild the missing 250310 Ctr2 (N702_N503) subtracted peak file from its MACS2
# peaks.xls (xls start is 1-based -> BED start-1), subtract the lab blacklist the same way the
# lab files were made (checked on Ctr1 first), and ask whether a six-file >=2 / >=200 bp
# consensus also reproduces Epi/ATAC_ctrl.bed.
set -euo pipefail
BT=/data2/codex/work/environments/mariner_env/bin/bedtools
D=/data2/rs_256/workdir/Func_annotation_v2/subtracted_bedfiles
BL=/data2/rs_256/workdir/Func_annotation_v2/250123blacklist.bed
X=/data/rs_256/atac_workdir/macs2.narrow.all.frag.aug18
S=/data2/codex/work/scratch/opus_audit/atac_counts_verify/epi
xls2bed() { grep -v '^#' "$1" | awk 'NF>5 && $1!="chr"{OFS="\t"; print $1,$2-1,$3,$10}' | sort -k1,1 -k2,2n; }
# 1) method check on Ctr1 250310
C1=250310_ATAC_N702_N501_BAP1_MATH1_Ctr1_P100_S1_L006_aligned_reads
xls2bed $X/${C1}_peaks.xls > $S/c1_macs.bed
$BT subtract -a $S/c1_macs.bed -b $BL | sort -k1,1 -k2,2n | cut -f1-3 > $S/c1_sub_partial.bed
$BT subtract -A -a $S/c1_macs.bed -b $BL | sort -k1,1 -k2,2n | cut -f1-3 > $S/c1_sub_whole.bed
cut -f1-3 $D/${C1}_peaks.narrowPeak_subtracted.bed | sort -k1,1 -k2,2n > $S/c1_lab.bed
for m in partial whole; do echo "Ctr1 rebuild ($m subtraction): $(wc -l < $S/c1_sub_$m.bed) rows; identical to lab file: $(comm -12 <(awk '{print $1":"$2"-"$3}' $S/c1_sub_$m.bed|sort) <(awk '{print $1":"$2"-"$3}' $S/c1_lab.bed|sort) | wc -l) of $(wc -l < $S/c1_lab.bed)"; done
# 2) rebuild Ctr2 with the matching method
C2=250310_ATAC_N702_N503_BAP1_MATH1_Ctr2_P100_S3_L006_aligned_reads
xls2bed $X/${C2}_peaks.xls > $S/c2_macs.bed
$BT subtract -a $S/c2_macs.bed -b $BL | sort -k1,1 -k2,2n | cut -f1-3 > $S/c2_sub.bed
echo "Ctr2 rebuilt: $(wc -l < $S/c2_macs.bed) MACS2 peaks; $(wc -l < $S/c2_sub.bed) after blacklist subtraction"
# 3) six-file consensus
FILES=( $(ls $S/*Ctr*.s.bed) $S/c2_sub.bed )
echo "files: ${#FILES[@]}"
$BT multiinter -i "${FILES[@]}" | awk '$4>=2' | cut -f1-3 | $BT merge -i - | awk '($3-$2)>=200' > $S/ge2of6_w200.bed
echo "six-file >=2, >=200 bp: $(wc -l < $S/ge2of6_w200.bed) regions; identical to lab ATAC_ctrl.bed: $(comm -12 <(awk '{print $1":"$2"-"$3}' $S/ge2of6_w200.bed|sort) <(awk '{print $1":"$2"-"$3}' $S/lab_ctrl.s.bed|sort) | wc -l) of $(wc -l < $S/lab_ctrl.s.bed)"
echo "lab ATAC_ctrl regions overlapping no Ctr2 peak-supported >=2-of-6 region change: count of lab regions not fully inside six-file >=2 coverage: $($BT intersect -v -f 1.0 -a $S/lab_ctrl.s.bed -b $S/ge2of6_w200.bed | wc -l)"
