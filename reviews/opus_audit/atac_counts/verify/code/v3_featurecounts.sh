#!/usr/bin/env bash
# /data2/codex/research/reviews/opus_audit/atac_counts/verify/code/v3_featurecounts.sh
# Independent recount (Subread featureCounts 2.0.1, not the auditor's parquet/bin path) of the 75,867
# full-peak DiffBind regions in the 12 realigned adult ATAC BAMs (251126 lab realignment).
#   reads mode: each mate counted (what the lab table holds, per v2 check)
#   frags mode: -p, one count per pair
# MAPQ>=15 (DiffBind mapQCth), primary only, duplicates kept, any overlap, 3 threads.
set -euo pipefail
FC=/home/ubuntu/miniconda3/bin/featureCounts
S=/data2/codex/work/scratch/opus_audit/atac_counts_verify
O=/data2/codex/research/reviews/opus_audit/atac_counts/verify/results
BAMS=()
for i in 1 2 3 4 5 6; do BAMS+=(/data/rs_256/atac_workdir/aligned.aug10/251126_ATAC_adult/sorted_ATACctrl${i}_aligned_reads.bam); done
for i in 1 2 3 4 5 6; do BAMS+=(/data/rs_256/atac_workdir/aligned.aug10/251126_ATAC_adult_mutant/sorted_ATACmut${i}_aligned_reads.bam); done
date -u +"start reads %Y-%m-%dT%H:%M:%SZ"
$FC -F SAF -a $S/fullpeak.saf -o $S/fc_reads.txt -T 3 -Q 15 -O --primary --tmpDir $S/fc_tmp "${BAMS[@]}"
date -u +"start frags %Y-%m-%dT%H:%M:%SZ"
$FC -F SAF -a $S/fullpeak.saf -o $S/fc_frags.txt -T 3 -Q 15 -O --primary -p --tmpDir $S/fc_tmp "${BAMS[@]}"
gzip -c $S/fc_reads.txt > $O/fc_reads.txt.gz; cp $S/fc_reads.txt.summary $O/
gzip -c $S/fc_frags.txt > $O/fc_frags.txt.gz; cp $S/fc_frags.txt.summary $O/
date -u +"end %Y-%m-%dT%H:%M:%SZ"
