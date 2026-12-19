#!/bin/bash
# research/reviews/opus_audit/fix_rerun/code/run_reruns.sh
# Rerun, in dependency order, every Opus script that reads work/retained/opus/fragments/ or the outputs of
# temporal_order, after the fragment parquets were regenerated with the fixed bam_fragments.py.
# All old outputs were first copied to superseded/ folders with suffix .halfpair (logs/commands.log).
# Each step writes its own log with a UTC start line, the command and a UTC exit line.
# Usage: bash run_reruns.sh STAGE   (STAGE = temporal | compartment | figures | checks | all)
set -euo pipefail
P=/data2/codex/work/environments/astra/bin/python
FR=/data2/codex/research/reviews/opus_audit/fix_rerun
T=/data2/codex/research/investigations/temporal_order
U=/data2/codex/research/investigations/ub_composition
export MPLCONFIGDIR=/data2/codex/work/cache/mpl OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2
STAGE=${1:-all}

run() {  # run LOGFILE WORKDIR CMD...
  local log=$1 wd=$2; shift 2
  { echo "# $(date -u +%FT%TZ) start (fix_rerun, full-pair fragments)"; echo "# CMD (cwd $wd): $*"; } > "$log"
  echo "# $(date -u +%FT%TZ) CMD (cwd $wd): $* > $log" >> $FR/logs/commands.log
  set +e
  (cd "$wd" && "$@") >> "$log" 2>&1
  local rc=$?
  set -e
  echo "# $(date -u +%FT%TZ) exit $rc" >> "$log"
  echo "# $(date -u +%FT%TZ) exit $rc $log" >> $FR/logs/commands.log
  if [ $rc -ne 0 ]; then echo "FAILED: $* (see $log)" >&2; exit $rc; fi
}

if [[ $STAGE == temporal || $STAGE == all ]]; then
  run $T/logs/temporal_v1.log $T $P -B code/temporal.py
  run $T/logs/p12_by_date.log $T $P -B code/p12_by_date.py
  run $T/logs/level_strata.log $T $P -B code/level_strata.py
  run $T/logs/summit_profiles.log $T $P -B code/summit_profiles.py
fi
if [[ $STAGE == compartment || $STAGE == all ]]; then
  for m in me3 ring1b ub ac; do
    run $U/logs/compartment_$m.log $U $P -B code/compartment_axis.py $m
  done
  { echo "# $(date -u +%FT%TZ) fix_rerun: compartment_axis.py reran for me3 ring1b ub ac (exit 0 each); k4 and me1 not rerun (adult public libraries only)"; } > $U/logs/compartment_status.log
  run $U/logs/compartment_summary.log $U $P -B code/compartment_summary.py
  run $U/logs/compartment_matched.log $U $P -B code/compartment_matched.py
fi
if [[ $STAGE == figures || $STAGE == all ]]; then
  run $U/logs/figure_main.log $U $P -B code/figure_main.py
  run $U/logs/hox_snr_check.log $U $P -B code/hox_snr_check.py
  run $U/logs/figure_polycomb.log $U $P -B code/figure_polycomb.py
fi
if [[ $STAGE == checks || $STAGE == all ]]; then
  # auditor's script (read-only use): recomputes ctrl_dev with all / held-out / selection-date controls on the new counts
  run $FR/logs/temporal_audit_newcounts.log $FR $P -B /data2/codex/research/reviews/opus_audit/code_main/code/temporal_audit.py \
      $T/results $FR/results/temporal_audit_newcounts --check $T/results/heldout_groups.tsv
  run $FR/logs/ring1b_260810.log $FR $P -B code/ring1b_260810.py $FR/results
  run $FR/logs/compare_outputs.log $FR $P -B code/compare_outputs.py $FR $FR/results/temporal_audit_newcounts
fi
echo "# $(date -u +%FT%TZ) run_reruns.sh $STAGE done" >> $FR/logs/commands.log
