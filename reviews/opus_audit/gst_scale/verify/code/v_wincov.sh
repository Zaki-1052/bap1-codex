#!/bin/bash
# research/reviews/opus_audit/gst_scale/verify/code/v_wincov.sh
# Read counts (MAPQ >= 30; bedcov default filter UNMAP, SECONDARY, QCFAIL, DUP; reads, not fragments; no
# endpoint dedup; no proper-pair filter) overlapping each of the 199,515 autosomal lab DiffBind windows
# (win_all_id.sorted.bed, 4th column = row index in MeCP2_annotated.txt). Used for the held-out enrichment
# (GS3) and for the per-batch no-sig window aggregate (GS2).
# Usage: v_wincov.sh <track_name> <bam>   Output: scratch wincov_<track>.tsv
set -euo pipefail
T=$1; B=$2
S=/data2/codex/work/scratch/opus_audit/gst_scale_verify
ST=/data2/codex/work/environments/mariner_env/bin/samtools
$ST bedcov -c -Q 30 $S/win_all_id.sorted.bed "$B" | cut -f4,6 > $S/wincov_$T.tsv
tot=$($ST view -c -q 30 -F 0x704 "$B" $(for i in $(seq 1 19); do printf "chr%s " $i; done))
echo -e "$T\t$tot" > $S/wintotal_$T.tsv
echo "$(date -u +%FT%TZ) $T windows=$(wc -l < $S/wincov_$T.tsv) total_q30_aut_reads=$tot"
