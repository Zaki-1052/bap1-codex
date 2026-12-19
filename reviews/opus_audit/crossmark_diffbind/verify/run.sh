#!/usr/bin/env bash
# research/reviews/opus_audit/crossmark_diffbind/verify/run.sh
# Commands as actually run (20:45-21:00 UTC Dec 19 2026), in order.
set -euo pipefail
cd /data2/codex/research/reviews/opus_audit/crossmark_diffbind/verify
PY=/data2/codex/work/environments/astra/bin/python
SCR=/data2/codex/work/scratch/opus_audit/crossmark_diffbind_verify
RENV="conda run --prefix /home/ubuntu/miniconda3/envs/R_env"
$PY code/lab_tables_check.py results > logs/lab_tables_check.log 2>&1
$PY code/recount.py $SCR > logs/recount.log 2>&1
$PY code/shares.py $SCR results > logs/shares.log 2>&1
OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 R_LIBS= R_LIBS_USER= $RENV Rscript code/deseq_refs.R $SCR results > logs/deseq_refs.log 2>&1
OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 R_LIBS= R_LIBS_USER= $RENV Rscript code/deseq_refs.R $SCR results indepfilter > logs/deseq_refs_indepfilter.log 2>&1
$PY code/pca_check.py $SCR results > logs/pca_check.log 2>&1
$PY code/overlap_subset.py $SCR results > logs/overlap_subset.log 2>&1
R_LIBS= R_LIBS_USER= $RENV Rscript code/find_results_calls.R > logs/diffbind_results_calls.log 2>&1
# DiffBind source dumps (dba.plotPCA, pv.getPlotData, pv.pcmask, pv.plotPCA) were inline Rscript -e calls; outputs in logs/*_source.log
