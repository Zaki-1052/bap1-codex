#!/bin/bash
# research/reviews/opus_audit/code_main/code/run_compartment_fixed.sh
# Recount compartment x distance x class tables with corrected P12/RING1B fragments (sequential, 1 process).
set -euo pipefail
P=/data2/codex/work/environments/astra/bin/python
D=/data2/codex/research/reviews/opus_audit/code_main
cd $D
for m in me3 ring1b ub ac; do
  echo "# $(date -u +%FT%TZ) start $m"
  $P -B code/compartment_axis_fixedfrag.py $m
done
$P -B code/compartment_matched_audit.py results/compartment_fixedfrag results/matched_contrasts_fixedfrag.tsv
echo "# $(date -u +%FT%TZ) done"
