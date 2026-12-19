#!/bin/bash
# research/reviews/opus_audit/align_filters/verify/code/inline_checks.sh
# Small verifier computations kept in one logged script: lab call counts from archived DiffBind results,
# MeCP2 calls in chr8 30-43 Mb, MeCP2 lab broadPeak format and q-value mass, lab MACS2 redundant rates,
# samtools markdup removed fractions, and RING1B library-size ratio shifts after deduplication.
set -euo pipefail
V=/data2/codex/research/reviews/opus_audit/align_filters/verify
S=/data2/codex/work/scratch/opus_audit/align_filters_verify
DPA=/data2/rs_256/workdir/DPA
echo "[$(date -u '+%F %T UTC')] start"
calls() { awk -F'\t' 'NR==1{for(i=1;i<=NF;i++){if($i=="FDR")q=i; if($i=="Fold")f=i}} NR>1{n++; if($q<0.05){c++; if($f>0)u++; else d++}} END{printf "rows %d calls %d up %d down %d\n", n, c, u, d}' "$1"; }
echo "-- archived lab calls (FDR<0.05)"
for r in early/250823_Bap1_early_K119ub/250823_Bap1_early_K119ub fin_forfigures/260929_adult_Ring1B_3rep/260929_adult_Ring1B_3rep MeCP2/260806_MeCP2_adult_filtered_final/260806_MeCP2_adult_filtered_final Milo/261012_Milo_K119ub_ctrl_dev_diffbind/261012_Milo_K119ub_ctrl_dev_diffbind Milo/261011_Milo_H2AK119ub_ctrl_dev_diffbind/261011_Milo_H2AK119ub_ctrl_dev_diffbind early/261008_P12K119ub_originaldb/261008_P12K119ub_originaldb; do
  echo "$(basename $r): $(calls $DPA/${r}_diffbind_results.txt)"; done
echo "-- MeCP2 adult run, chr8:30,000,000-43,000,000"
awk -F'\t' 'NR>1 && $1=="chr8" && $2<43000000 && $3>30000000{b++; if($11<0.05){c++; if($9>0)u++}} END{print "block sites", b, "calls", c, "up", u}' $DPA/MeCP2/260806_MeCP2_adult_filtered_final/260806_MeCP2_adult_filtered_final_diffbind_results.txt
echo "-- MeCP2 lab broadPeak files: columns, peaks (all / chr1-19XY), -log10 q mass"
for i in 1 2; do f=$(ls /data/rs_256/workdir/blklist_subtract/subtracted_bedfiles/250917_index_${i}_*GST-MeCP2*_peaks_subtracted.bed)
  awk -F'\t' -v n=$(basename $f) '{k++; nc[NF]++; if($1 ~ /^chr([0-9]+|X|Y)$/) m++; if($9<2) w++; if(k==1||$9<mn) mn=$9} END{for(c in nc) printf "%s ncol %s; ", n, c; printf "peaks %d main %d min_-log10q %.3f frac_-log10q<2 %.3f\n", k, m, mn, w/k}' $f; done
echo "-- lab MACS2 redundant rates (RING1B 260810 narrow dedup runs; MeCP2 S1/S2 broad dedup runs)"
for f in /data2/rs_256/workdir/aligned.aug10/logs/sorted_260810_index_*_RING1B_*_aligned_reads.dedup.macs2 /data/rs_256/workdir/aligned.aug10/logs/250917_index_[12]_*GST-MeCP2*.broad.dedup.macs2; do
  echo "$(basename $f): $(grep -o 'Redundant rate of treatment: [0-9.]*' $f)"; done
echo "-- samtools markdup -r: records removed"
for f in $V/logs/ring1b_dedup.log $V/logs/ring1b_dedup_lane34.log $V/logs/ring1b_dedup_lane56.log; do
  awk '/ start /{b=$5} /in  records/{i=$NF} /out records/{printf "%s removed %.4f (in %d out %d)\n", b, 1-$NF/i, i, $NF}' $f; done
grep -H "ESTIMATED_LIBRARY_SIZE" $S/ring1b_dedup/*markdup_stats.txt | sed 's|.*/||'
echo "-- RING1B mutant/control log2 library-size ratio per pair (DiffBind MAPQ>=15 reads), before and after dedup"
python3 - $V/logs/harness_ring1b_sumTRUE_q15.log $V/logs/harness_ring1b_sumTRUE_q15_dedup.log <<'PY'
import re, sys, math
def libs(p):
    for l in open(p):
        if "library sizes:" in l: return dict((k, int(v)) for k, v in re.findall(r"(\w+)=(\d+)", l.split("library sizes:")[1]))
a, b = libs(sys.argv[1]), libs(sys.argv[2])
for i in (1, 2, 3):
    pre = math.log2(a[f"mut{i}"] / a[f"ctrl{i}"]); post = math.log2(b[f"mut{i}"] / b[f"ctrl{i}"])
    print(f"pair {i}: before {pre:+.3f} after {post:+.3f} shift {post - pre:+.3f}")
PY
echo "[$(date -u '+%F %T UTC')] end"
