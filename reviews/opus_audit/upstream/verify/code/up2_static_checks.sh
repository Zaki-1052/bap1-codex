#!/bin/bash
# research/reviews/opus_audit/upstream/verify/code/up2_static_checks.sh
# Static evidence for UP2/UP3 cited in the README: code grep, consensus and per-library peak counts in the
# Cre regions, file times, and the chromosome tally of K119ub_ctrl.bed.
set -euo pipefail
I=/data2/codex/research/investigations
EPI=/data2/rs_256/workdir/Func_annotation_v2/subtracted_bedfiles/consensus/Epi
SUB=/data2/rs_256/workdir/Func_annotation_v2/subtracted_bedfiles
echo "== grep (unfiltered, case-insensitive) for cre|blacklist|clean|artifact in the four O1/O2/O3 scripts"
grep -n -i -E "cre|blacklist|clean|artifact" $I/ub_composition/code/composition.py $I/ub_composition/code/crosstab.py \
  $I/ub_composition/code/compartment_axis.py $I/temporal_order/code/temporal.py || true
echo "== same grep restricted to whole-word cre / blacklist / clean / artifact"
grep -n -i -w -E "cre|blacklist|clean|artifact|artifacts|cre_artifact_blacklist" $I/ub_composition/code/composition.py \
  $I/ub_composition/code/crosstab.py $I/ub_composition/code/compartment_axis.py $I/temporal_order/code/temporal.py || true
echo "== Epi control consensus intervals in the three Cre regions"
for f in $EPI/{K27me3_ctrl,K27ac_ctrl,K4me3_ctrl,ATAC_ctrl,K119ub_ctrl}.bed; do
  echo -n "$(basename $f) total=$(wc -l < $f) "
  awk 'BEGIN{a=0;b=0;c=0} ($1=="chr8" && $3>30000000 && $2<43000000){a++} ($1=="chr8" && $3>49660000 && $2<49835000){b++} ($1=="chr6" && $3>64725000 && $2<64735000){c++} END{print "block="a, "insert="b, "atoh1="c}' $f
done
echo "== per-library H2AK119ub and H3K27me3 calls in the chr8 30-43 Mb block"
for f in $SUB/*H2AK119ub*subtracted.bed $SUB/*H3K27me3*subtracted.bed; do
  echo "$(basename $f) $(awk 'BEGIN{a=0} ($1=="chr8" && $3>30000000 && $2<43000000){a++} END{print a}' $f)"
done
echo "== file times"
stat -c '%y %n' /data2/rs_256/workdir/Func_annotation_v2/chr6_chr8_artifacts.bed $EPI/*_ctrl.bed
echo "== K119ub_ctrl.bed rows per chromosome"
cut -f1 $EPI/K119ub_ctrl.bed | sort | uniq -c | sort -k2,2V
echo "rows excluding chrM and chrY: $(awk '$1!="chrM" && $1!="chrY"' $EPI/K119ub_ctrl.bed | wc -l)"
