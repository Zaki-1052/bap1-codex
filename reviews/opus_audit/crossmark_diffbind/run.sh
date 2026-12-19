#!/usr/bin/env bash
# research/reviews/opus_audit/crossmark_diffbind/run.sh
# Rerun the cross-mark DiffBind audit in order. Inputs are read-only lab files and retained
# fragment parquets listed in README.md. About 25 min counting + 10 min per factorial variant
# on a lightly loaded machine; uses <= 3 threads. Assembled from the commands actually run (see logs);
# not executed end to end as a single script.
set -euo pipefail
U=/data2/codex/research/reviews/opus_audit/crossmark_diffbind
PY=/data2/codex/work/environments/astra/bin/python
RENV=/home/ubuntu/miniconda3/envs/R_env
mkdir -p /data2/codex/work/scratch/opus_audit/crossmark_diffbind
export MPLCONFIGDIR=/data2/codex/work/scratch/opus_audit/crossmark_diffbind/mpl OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
cd "$U"
$PY code/lab_tables.py                    > logs/lab_tables.log 2>&1        # lab tables vs BEDs
conda run --no-capture-output --prefix "$RENV" Rscript code/blacklist_export.R > logs/blacklist_export.log 2>&1
$PY code/dropped_vs_blacklist.py       > logs/dropped_vs_blacklist.log 2>&1
conda run --no-capture-output --prefix "$RENV" Rscript code/diffbind_internals.R > logs/diffbind_internals.log 2>&1
$PY code/count_fragments.py               > logs/count_fragments.log 2>&1   # ~23 min
for v in q15 q0; do
  conda run --no-capture-output --prefix "$RENV" Rscript code/factorial.R "$U" "$v" > logs/factorial_$v.log 2>&1
done
$PY code/pca_and_filter.py                > logs/pca_and_filter.log 2>&1
$PY code/class_shares.py                  > logs/class_shares.log 2>&1
conda run --no-capture-output --prefix "$RENV" Rscript code/quiet_arm.R > logs/quiet_arm.log 2>&1
conda run --no-capture-output --prefix "$RENV" Rscript code/deseq_alt.R > logs/deseq_alt.log 2>&1
$PY code/filter_and_labstats.py           > logs/filter_and_labstats.log 2>&1
$PY code/colocalization.py                > logs/colocalization.log 2>&1
$PY code/claims_table.py                  > logs/claims_table.log 2>&1
