#!/bin/bash
# research/reviews/opus_audit/upstream/verify/code/ub_union_check.sh
# Verifier check V4 (UP3 key number): is K119ub_ctrl.bed the bedtools-merge union of the two named
# control H2AK119ub calls (240103 ctrl_1 and 240725 ctrl-1)? Also DiffBind overlay row counts.
set -euo pipefail
BT=/data2/codex/work/environments/mariner_env/bin/bedtools
D=/data2/rs_256/workdir/Func_annotation_v2/subtracted_bedfiles
S=/data2/codex/work/scratch/opus_audit/upstream_verify
A=$D/240103_index_1_BAP1_P68_ctrl_1_H2AK119ub_S10_L001_aligned_reads_treat.stringent.sort_subtracted.bed
B=$D/240725-index-1-BAP1-P51-ctrl-1-H2AK119ub_S1_L007_aligned_reads_treat.stringent.sort_subtracted.bed
T=$D/consensus/Epi/K119ub_ctrl.bed
cut -f1-3 $A $B | sort -k1,1 -k2,2n | $BT merge -i - > $S/ub_union2.bed
cut -f1-3 $T | sort -k1,1 -k2,2n > $S/ub_ctrl_sorted.bed
echo "union rows: $(wc -l < $S/ub_union2.bed)   K119ub_ctrl rows: $(wc -l < $S/ub_ctrl_sorted.bed)"
echo "chromosomes in K119ub_ctrl: $(cut -f1 $S/ub_ctrl_sorted.bed | sort -u | tr '\n' ' ')"
# exact and +/-1 bp interval matches
awk 'NR==FNR{k[$1":"$2":"$3]=1; next} {e=0; for(a=-1;a<=1;a++) for(b=-1;b<=1;b++) if(($1":"($2+a)":"($3+b)) in k) e=1; m+=e; n++} END{print "K119ub_ctrl intervals with a union interval within +/-1 bp at both ends:", m, "of", n}' $S/ub_union2.bed $S/ub_ctrl_sorted.bed
awk 'NR==FNR{k[$1":"$2":"$3]=1; next} {if(($1":"$2":"$3) in k) m++; n++} END{print "exact matches:", m, "of", n}' $S/ub_union2.bed $S/ub_ctrl_sorted.bed
$BT jaccard -a $S/ub_union2.bed -b $S/ub_ctrl_sorted.bed
# alternative: union of all six control H2AK119ub calls, for contrast
cut -f1-3 $D/*ctrl*H2AK119ub*subtracted.bed | sort -k1,1 -k2,2n | $BT merge -i - > $S/ub_union6.bed
echo "union of all control H2AK119ub calls in folder ($(ls $D/*ctrl*H2AK119ub*subtracted.bed | wc -l) files): rows $(wc -l < $S/ub_union6.bed)"
$BT jaccard -a $S/ub_union6.bed -b $S/ub_ctrl_sorted.bed
echo "--- DiffBind overlays (rows, autosomal rows)"
for f in /data2/codex/repos/early-modality/data/PI/adult/K119ub_fullpeak_{up,down,invariant}.bed; do
  echo "$(basename $f) rows=$(grep -vc '^#' $f) chr1-19=$(awk '$1 ~ /^chr([1-9]|1[0-9])$/' $f | wc -l) min_start_mod50_zero=$(awk '$2%50==0' $f | wc -l)"
done
# Added after the first run (executed separately at about 20:04 UTC; output appended to logs/ub_union_check.log):
# which union intervals are missing from K119ub_ctrl, and how many lie in the three Cre regions
$BT intersect -v -a $S/ub_union2.bed -b $S/ub_ctrl_sorted.bed | awk '{if(($1=="chr8"&&$3>30000000&&$2<43000000)||($1=="chr8"&&$3>49660000&&$2<49835000)||($1=="chr6"&&$3>64725000&&$2<64735000)) c++; n++} END{print "union intervals absent from K119ub_ctrl:", n, "of which in Cre regions:", c}'
