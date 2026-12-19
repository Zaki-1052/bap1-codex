#!/bin/bash
# research/reviews/opus_audit/coverage_matrix/verify/sign_concordance.sh
# Confirms the Fold sign convention of headerless 401 bp DiffBind exports (is column 7 = mutant?)
# by overlapping their FDR<0.05 calls with the full-peak up/down BEDs, whose 'up' label equals
# Fold>0 in the headed (Conc_mut|Conc_ctrl) P12 full-peak table (3,193 vs 3,192; 7,144 vs 7,144).
# Read only.
BT=/data2/codex/work/environments/mariner_env/bin/bedtools
EM=/data2/codex/repos/early-modality/data
DPA=/data2/rs_256/workdir/DPA
S=/data2/codex/work/scratch/opus_audit/coverage_matrix_verify
echo "[$(date -u '+%F %T') UTC] start"
run() { # name table upbed downbed
  awk -F'\t' '$1!="seqnames" && $11+0<0.05 {print $1"\t"$2"\t"$3"\t"($9>0?"pos":"neg")}' "$2" | sort -k1,1 -k2,2n > $S/$1.sig.bed
  for lab in up down; do
    bed=$3; [ $lab = down ] && bed=$4
    sort -k1,1 -k2,2n "$bed" | cut -f1-3 > $S/$1.$lab.bed
    for s in pos neg; do
      n=$(awk -v s=$s '$4==s' $S/$1.sig.bed | $BT intersect -u -a - -b $S/$1.$lab.bed | wc -l)
      echo "CONC	$1	sig_${s}_overlapping_fullpeak_${lab}=$n"
    done
  done
}
run K119ub_v2 $DPA/fin_forfigures/H2AK119ub_adult_BAP1_v2/H2AK119ub_adult_BAP1_v2_diffbind_results.txt $EM/PI/adult/K119ub_fullpeak_up.bed $EM/PI/adult/K119ub_fullpeak_down.bed
run K119ub_original $DPA/original/H2AK119ub_adult_BAP1/H2AK119ub_adult_BAP1_diffbind_results.txt $EM/PI/adult/K119ub_fullpeak_up.bed $EM/PI/adult/K119ub_fullpeak_down.bed
run K27me3_adult401 $DPA/fin_forfigures/H3K27me3_adult_BAP1/H3K27me3_adult_BAP1_diffbind_results.txt $EM/fullpeak/K27me3_fullpeak_up.bed $EM/fullpeak/K27me3_fullpeak_down.bed
run K27ac_adult401 $DPA/fin_forfigures/H3K27ac_adult_BAP1/H3K27ac_adult_BAP1_diffbind_results.txt $EM/fullpeak/K27ac_fullpeak_up.bed $EM/fullpeak/K27ac_fullpeak_down.bed
run K27me3_P12_CT401 $DPA/early/K27me3_P12_08052025_CT/K27me3_P12_08052025_CT_diffbind_results.txt $EM/fullpeak/P12_H3K27me3_fullpeak_up.bed $EM/fullpeak/P12_H3K27me3_fullpeak_down.bed
# P12 full-peak table vs its BEDs: line-level identity check
awk -F'\t' '$1!="seqnames" && $11+0<0.05 && $9>0 {print $1"\t"$2"\t"$3}' $DPA/early/261031_P12_K27me3_fullpeak/261031_P12_K27me3_fullpeak_diffbind_results.txt | sort -u > $S/p12me3_table_up.bed
sort -u $EM/fullpeak/P12_H3K27me3_fullpeak_up.bed | cut -f1-3 > $S/p12me3_bed_up.bed
echo "P12ME3_UP table_unique=$(wc -l < $S/p12me3_table_up.bed) bed_unique=$(wc -l < $S/p12me3_bed_up.bed) table_not_in_bed=$(comm -23 $S/p12me3_table_up.bed $S/p12me3_bed_up.bed | wc -l) bed_not_in_table=$(comm -13 $S/p12me3_table_up.bed $S/p12me3_bed_up.bed | wc -l)"
comm -23 $S/p12me3_table_up.bed $S/p12me3_bed_up.bed | head -3 | sed 's/^/  table_only: /'
comm -13 $S/p12me3_table_up.bed $S/p12me3_bed_up.bed | head -3 | sed 's/^/  bed_only: /'
echo "BEDLINES unique vs total:"; for f in $EM/PI/adult/K119ub_fullpeak_*.bed $EM/fullpeak/*.bed; do echo "  $(basename $f) total=$(wc -l < $f) unique3=$(cut -f1-3 $f | sort -u | wc -l)"; done
echo "[$(date -u '+%F %T') UTC] done"
