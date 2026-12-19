#!/bin/bash
# research/reviews/opus_audit/gst_scale/verify/code/v_heldout_count.sh
# Scale-free window enrichment for one GST BAM: reads (MAPQ >= 30, flags 0x704 excluded, each read counted once
# via the multi-region iterator -M) overlapping the merged lab UP, DOWN and all-window BEDs.
# Usage: v_heldout_count.sh <track_name> <bam>   Output: scratch heldout_<track>.tsv
set -euo pipefail
T=$1; B=$2
S=/data2/codex/work/scratch/opus_audit/gst_scale_verify
ST=/data2/codex/work/environments/mariner_env/bin/samtools
up=$($ST view -c -M -q 30 -F 0x704 -L $S/win_up.merged.bed "$B")
dn=$($ST view -c -M -q 30 -F 0x704 -L $S/win_down.merged.bed "$B")
al=$($ST view -c -M -q 30 -F 0x704 -L $S/win_all.merged.bed "$B")
echo -e "$T\t$up\t$dn\t$al" > $S/heldout_$T.tsv
echo "$(date -u +%FT%TZ) $T up=$up down=$dn all=$al"
