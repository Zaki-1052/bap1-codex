#!/usr/bin/env bash
# research/reviews/opus_audit/gst_young/verify/code/run_featurecounts.sh
# Independent fragment counts for the 30 GST-MeCP2 BAMs on the lab's adult regions (plus whole-chromosome
# features for library-size totals), using featureCounts (Subread) directly on the lab BAMs. This bypasses
# the auditor's HDF5 fragment store and interval code. Fragments (read pairs) with both ends aligned,
# non-chimeric, MAPQ >= 15 (at least one end, featureCounts rule), duplicates kept, any overlap counted for
# every feature it touches (-O).
set -euo pipefail
FC=/home/ubuntu/miniconda3/envs/cleave/bin/featureCounts
SCR=/data2/codex/work/scratch/opus_audit/gst_young_verify
BAMDIR=/data2/rs_256/workdir/aligned.aug10/sorted
mapfile -t BAMS < <(ls ${BAMDIR}/2*_Bap1_Math1_*_GST-MeCP2_*_aligned_reads.bam)
echo "n_bams ${#BAMS[@]}"
[ "${#BAMS[@]}" -eq 30 ] || { echo "expected 30 BAMs"; exit 2; }
printf "%s\n" "${BAMS[@]}" > ${SCR}/bam_list.txt
$FC -F SAF -a ${SCR}/adult_regions_plus_whole.saf -o ${SCR}/fc_adult.txt \
    -p --countReadPairs -B -C -Q 15 -O --minOverlap 1 -T 3 --tmpDir ${SCR} "${BAMS[@]}"
