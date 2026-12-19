#!/bin/bash
# research/reviews/opus_audit/code_delegates_1/verify/code/v0_mut_peak_provenance.sh
# Verifier step V0 (F4/F5 provenance): do the Epi K119ub mut/consensus sets and the adult DiffBind full-peak
# sets derive from the 12 outcome libraries? Counts intervals hit by the union of the six adult mutant and the
# six adult control per-library SEACR files. This is the RERUN block of logs/v0_mut_peak_provenance.log
# (the first, inline run used the glob *_mut*H2AK119ub*, which missed the two hyphenated 240725 mutant files).
set -euo pipefail
BT=/data2/codex/work/environments/mariner_env/bin/bedtools
S=/data2/codex/work/scratch/opus_audit/code_delegates_1_verify
cd /data2/rs_256/workdir/Func_annotation_v2/subtracted_bedfiles
date -u +%FT%TZ
ls | grep -v '^\.' | grep H2AK119ub | grep -E '^(230927|240103|240725|250514)' | grep -E '_mut|-mut-' | tee $S/mut6_files.txt
ls | grep -v '^\.' | grep H2AK119ub | grep -E '^(230927|240103|240725|250514)' | grep -E 'ctrl' | tee $S/ctrl6_files.txt
cat $(cat $S/mut6_files.txt) | cut -f1-3 | sort -k1,1 -k2,2n | $BT merge > $S/mut6_union.bed
cat $(cat $S/ctrl6_files.txt) | cut -f1-3 | sort -k1,1 -k2,2n | $BT merge > $S/ctrl6_union_v.bed
for e in K119ub_mut K119ub_mut_v3 K119ub_consensus K119ub_consensus_v3 K119ub_ctrl; do E=consensus/Epi/$e.bed
 echo "$e n=$(wc -l < $E) hit_by_mut6=$($BT intersect -u -a $E -b $S/mut6_union.bed | wc -l) hit_by_ctrl6=$($BT intersect -u -a $E -b $S/ctrl6_union_v.bed | wc -l) hit_by_neither=$($BT intersect -v -a $E -b $S/mut6_union.bed | $BT intersect -v -a - -b $S/ctrl6_union_v.bed | wc -l)"; done
for k in up down invariant; do E=/data2/codex/repos/early-modality/data/PI/adult/K119ub_fullpeak_$k.bed; echo "DiffBind $k n=$(wc -l < $E) hit_by_mut6=$($BT intersect -u -a $E -b $S/mut6_union.bed | wc -l) hit_by_ctrl6=$($BT intersect -u -a $E -b $S/ctrl6_union_v.bed | wc -l) hit_by_neither=$($BT intersect -v -a $E -b $S/mut6_union.bed | $BT intersect -v -a - -b $S/ctrl6_union_v.bed | wc -l)"; done
date -u +%FT%TZ
