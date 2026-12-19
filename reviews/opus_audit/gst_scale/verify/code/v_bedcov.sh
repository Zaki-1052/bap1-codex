#!/bin/bash
# research/reviews/opus_audit/gst_scale/verify/code/v_bedcov.sh
# Independent depth-scale gene-body counts for one GST BAM (finding GS1 check).
# Counts reads (not fragments; both mates count; no endpoint dedup) with MAPQ >= 30 overlapping each gene body
# (samtools bedcov -c; default filter excludes UNMAP, SECONDARY, QCFAIL, DUP), and the library's total
# MAPQ >= 30 reads on chr1-19 with the same flag filter (samtools view -c -q 30 -F 0x704).
# Usage: v_bedcov.sh <track_name> <bam>
set -euo pipefail
T=$1; B=$2
S=/data2/codex/work/scratch/opus_audit/gst_scale_verify
ST=/data2/codex/work/environments/mariner_env/bin/samtools
echo "start $(date -u +%FT%TZ) $T $B"
# genes4.bed (cut -f1-4 of genes.bed) is written once before launch; the first launch rewrote it inside each
# of the first four jobs (a race); row counts of every output are checked afterwards (expect 20,087).
$ST bedcov -c -Q 30 $S/genes4.bed "$B" > $S/bedcov_$T.tsv
tot=$($ST view -c -q 30 -F 0x704 "$B" $(for i in $(seq 1 19); do printf "chr%s " $i; done))
echo -e "$T\t$tot" > $S/total_$T.tsv
echo "end $(date -u +%FT%TZ) $T total_q30_aut_reads=$tot genes=$(wc -l < $S/bedcov_$T.tsv)"
