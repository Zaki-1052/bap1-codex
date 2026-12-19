#!/bin/bash
# research/reviews/opus_audit/code_main/code/run_compartment_clean.sh
set -euo pipefail
P=/data2/codex/work/environments/astra/bin/python
cd /data2/codex/research/reviews/opus_audit/code_main
for m in ub ring1b me3; do echo "# $(date -u +%FT%TZ) start $m"; $P -B code/compartment_axis_cleanonly.py $m; done
$P -B code/compartment_matched_audit.py results/compartment_cleanonly results/matched_contrasts_cleanonly.tsv
echo "# $(date -u +%FT%TZ) done"
