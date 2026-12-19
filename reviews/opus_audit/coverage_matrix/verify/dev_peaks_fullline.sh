#!/bin/bash
# research/reviews/opus_audit/coverage_matrix/verify/dev_peaks_fullline.sh
# Re-checks the auditor's claim that three developmental H2AK119ub peak files equal the
# seacr.aug12.all.frag stringent calls minus the blacklist, comparing ALL columns (not only 1-3),
# and lists what the <120 bp SEACR folder actually contains. Read only.
BT=/data2/codex/work/environments/mariner_env/bin/bedtools
W=/data/rs_256/workdir
S=/data2/codex/work/scratch/opus_audit/coverage_matrix_verify
echo "[$(date -u '+%F %T') UTC] start"
echo "LS seacr.aug12 (<120 bp, dup-marked):"; ls $W/seacr.aug12 | sed 's/^/  /'
echo "LS seacr.aug12.dedup:"; ls $W/seacr.aug12.dedup | sed 's/^/  /'
for lib in sorted_H2AK119ub_ctrl_1_early sorted_H2AK119ub_ctrl_1_late sorted_H2AK119ub_ctrl_4_late; do
  src=$W/seacr.aug12.all.frag/${lib}_aligned_reads_treat.stringent.sort.bed
  sub=$W/blklist_subtract/subtracted_bedfiles/${lib}_aligned_reads_treat.stringent.sort_subtracted.bed
  $BT subtract -a $src -b $W/blklist_subtract/250123blacklist.bed | LC_ALL=C sort > $S/$lib.rebuilt
  LC_ALL=C sort $sub > $S/$lib.lab
  echo "FULLLINE	$lib	rebuilt=$(wc -l < $S/$lib.rebuilt)	lab=$(wc -l < $S/$lib.lab)	identical_all_columns=$(cmp -s $S/$lib.rebuilt $S/$lib.lab && echo yes || echo no)	ncol_lab=$(awk -F'\t' '{print NF}' $S/$lib.lab | sort -u | tr '\n' ',')"
done
echo "[$(date -u '+%F %T') UTC] done"
