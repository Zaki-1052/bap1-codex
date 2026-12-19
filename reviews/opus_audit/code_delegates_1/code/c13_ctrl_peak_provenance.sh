#!/bin/bash
# research/reviews/opus_audit/code_delegates_1/code/c13_ctrl_peak_provenance.sh
# Audit check C13 (provenance for F7): is Epi/K119ub_ctrl.bed derived from the six adult control H2AK119ub
# libraries whose shares are compared? Counts consensus intervals hit by each per-library SEACR stringent peak
# file, by their union, and compares consensus bp with bp called in >=2 of the 6 control libraries.
set -euo pipefail
BT=/data2/codex/work/environments/mariner_env/bin/bedtools
D=/data2/rs_256/workdir/Func_annotation_v2/subtracted_bedfiles
S=/data2/codex/work/scratch/opus_audit/code_delegates_1
mkdir -p "$S"
E=$D/consensus/Epi/K119ub_ctrl.bed
cd "$D"
for f in *ctrl*H2AK119ub*subtracted.bed; do
  echo "$f peaks=$(wc -l < "$f") consensus_intervals_hit=$($BT intersect -u -a "$E" -b "$f" | wc -l)"
done
cat *ctrl*H2AK119ub*subtracted.bed | cut -f1-3 | sort -k1,1 -k2,2n > "$S/ctrl6_cat.bed"
$BT merge -i "$S/ctrl6_cat.bed" > "$S/ctrl6_union.bed"
echo "consensus intervals: $(wc -l < "$E"); hit by union of 6 control libraries: $($BT intersect -u -a "$E" -b "$S/ctrl6_union.bed" | wc -l)"
awk '{s+=$3-$2}END{print "consensus bp",s}' "$E"
awk '{s+=$3-$2}END{print "union of 6 control libraries bp",s}' "$S/ctrl6_union.bed"
$BT multiinter -i *ctrl*H2AK119ub*subtracted.bed | awk '$4>=2{s+=$3-$2}END{print "bp called in >=2 of 6 control libraries", s}'
