#!/usr/bin/env bash
# research/reviews/opus_audit/norm_compare/code/run_all.sh
# Full rerun of the norm_compare unit, in the order used on 2026-12-19 (about 1.5 h on a loaded machine).
# Scratch: /data2/codex/work/scratch/opus_audit/norm_compare (counts, coverage, matrices, CSIF intermediates).
set -euo pipefail
cd /data2/codex/research/reviews/opus_audit/norm_compare/code
PY=/data2/codex/work/environments/astra/bin/python
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MPLCONFIGDIR=/data2/codex/work/cache/mpl
export R_LIBS_USER=/data2/codex/work/environments/mariner_env/astra-R R_LIBS_SITE=/data2/codex/work/environments/mariner_env/lib/R/library
unset R_LIBS
RUN="conda run --no-capture-output --prefix /data2/codex/work/environments/mariner_env Rscript"
# ChIPseqSpikeInFree source (not installed; functions are sourced):
#   curl -sSL -o ../../../../../work/scratch/opus_audit/norm_compare/ext/csif/csif.tar.gz \
#     https://github.com/stjude/ChIPseqSpikeInFree/archive/refs/heads/master.tar.gz   (sha256 17027e23...aa973)
$PY build_masks.py adult esc
$PY -c "from config import all_libraries; print('\n'.join(all_libraries().name))" | xargs -P 4 -I{} $PY count_pass.py {}
$PY aggregate.py            # includes the reproduction gate (Opus O1 depth-scale effects)
$PY export_r.py
$PY lab_percentile.py
$RUN r_factors.R
$PY methods.py
$PY summaries.py
for m in H2AK119ub H3K27ac H3K27me3; do $RUN r_calls.R $m; done
$RUN depth_concordance.R
# depth stability: adult H2AK119ub thinned to 1.45 M kept fragments, seeds 1-3
$PY -c "
import pandas as pd
lc = pd.read_csv('../results/library_counts.tsv', sep='\t')
s = lc[(lc.system == 'adult') & (lc.mark == 'H2AK119ub')]
for r in s.itertuples():
    for seed in [1, 2, 3]:
        print(r.name, round(1.45e6 / r.n_kept, 5), seed)" | xargs -n 3 sh -c "$PY count_pass.py \"\$0\" --downsample \"\$1\" --seed \"\$2\" --tag \"_ds1p45M_s\$2\""
for s in 1 2 3; do
  $PY aggregate.py _ds1p45M_s$s; $PY export_r.py _ds1p45M_s$s; $PY lab_percentile.py _ds1p45M_s$s
  $RUN r_factors.R _ds1p45M_s$s; $PY methods.py _ds1p45M_s$s
done
$PY depth_stability.py
# ESC H3K36me2 null control (with the ESC inputs for the input-shape bound)
for n in WT-plus-EV-input WT-EV-H3K36me2-rep1 WT-EV-H3K36me2-rep2 BAP1-KO-plus-EV-input Bap1KO-EV-H3K36me2-rep1 Bap1KO-EV-H3K36me2-rep2; do
  $PY count_pass.py "$n" --tag _k36
done
$PY aggregate.py _k36; $PY export_r.py _k36; $PY lab_percentile.py _k36; $RUN r_factors.R _k36; $PY methods.py _k36
$RUN csif_bins.R
$PY assumptions.py
$PY -c "import assumptions; assumptions.csif_binsize()"
$PY summaries.py
$PY report_tables.py
$PY figure.py
