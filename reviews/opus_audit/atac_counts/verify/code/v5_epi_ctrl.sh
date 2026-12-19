#!/usr/bin/env bash
# /data2/codex/research/reviews/opus_audit/atac_counts/verify/code/v5_epi_ctrl.sh
# Independent bedtools rebuild for AC4: is Epi/ATAC_ctrl.bed the >=2-of-5-control-file coverage
# (the sixth control, 250310 Ctr2 N702_N503, is absent on EC2), merged, width >= 200 (or >= 150)?
set -euo pipefail
BT=/data2/codex/work/environments/mariner_env/bin/bedtools
D=/data2/rs_256/workdir/Func_annotation_v2/subtracted_bedfiles
S=/data2/codex/work/scratch/opus_audit/atac_counts_verify/epi
mkdir -p $S
CT=( $(ls $D | grep -E "ATAC.*Ctr[0-9]" | grep -v '^\._') )
echo "control files used (${#CT[@]}):"; printf '  %s\n' "${CT[@]}"
FILES=()
for f in "${CT[@]}"; do cut -f1-3 $D/$f | sort -k1,1 -k2,2n > $S/${f%.bed}.s.bed; FILES+=($S/${f%.bed}.s.bed); done
$BT multiinter -i "${FILES[@]}" | awk '$4>=2' | cut -f1-3 | $BT merge -i - > $S/ge2.bed
LAB=$D/consensus/Epi/ATAC_ctrl.bed
sort -k1,1 -k2,2n $LAB | cut -f1-3 > $S/lab_ctrl.s.bed
for W in 0 150 200; do
  awk -v w=$W '($3-$2)>=w' $S/ge2.bed > $S/ge2_w$W.bed
  n=$(wc -l < $S/ge2_w$W.bed)
  same=$(comm -12 <(awk '{print $1":"$2"-"$3}' $S/ge2_w$W.bed | sort) <(awk '{print $1":"$2"-"$3}' $S/lab_ctrl.s.bed | sort) | wc -l)
  echo "rebuild >=2 of ${#CT[@]} files, width>=$W: $n regions; identical to lab ATAC_ctrl.bed: $same of $(wc -l < $S/lab_ctrl.s.bed)"
done
echo "lab ATAC_ctrl.bed min width: $(awk '{print $3-$2}' $S/lab_ctrl.s.bed | sort -n | head -1)"
