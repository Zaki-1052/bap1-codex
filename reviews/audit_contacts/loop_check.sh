#!/usr/bin/env bash
# reviews/audit_contacts/loop_check.sh
# Run in an independent copy with a new output folder. Set RESEARCH to a complete working research tree.
set -euo pipefail
cd "$(dirname "$0")"
source ../../code/activate.sh
export TMPDIR="$WORK/scratch/audit_contacts" POLARS_MAX_THREADS=1 JOBLIB_MULTIPROCESSING=0
mkdir -p "$TMPDIR"
export XDG_CACHE_HOME="$TMPDIR/cache" MPLCONFIGDIR="$TMPDIR/mpl"
dest=${1:?provide a new output directory}
mkdir "$dest"
run_audit_stage() {
    local stage=$1
    shift
    local log="$dest/$stage.log"
    printf '%q ' "$@" >"$log"
    printf '\n' >>"$log"
    if "$@" >>"$log" 2>&1; then echo 'exit 0' >>"$log"; else
        local rc=$?
        echo "exit $rc" >>"$log"
        cat "$log" >&2
        return "$rc"
    fi
}
run_audit_stage candidates "$PY" -u candidates.py "$dest"
run_audit_stage old "$MARINER/bin/Rscript" --vanilla old.R "$dest"
run_audit_stage check_h5 "$PY" -u check_h5.py "$dest"
run_audit_stage category_audit "$PY" -u category_audit.py "$dest"
run_audit_stage classes env -u R_LIBS_SITE -u R_LIBS_USER conda run --prefix "${PG_PREFIX:-/home/ubuntu/miniconda3/envs/R_pg}" Rscript --vanilla classes.R "$dest"
for name in adult P13; do
    run_audit_stage "native_$name" env PATH="$MARINER/bin:$PATH" "$MARINER/bin/Rscript" --vanilla native.R "$name" "$dest"
done
run_audit_stage identity "$PY" -u identity.py "$dest"
run_audit_stage refit env -u R_LIBS_SITE -u R_LIBS_USER conda run --prefix "${DIFFHIC_PREFIX:-/home/ubuntu/miniconda3/envs/diffHiC}" Rscript --vanilla refit.R "$dest"
run_audit_stage selection "$PY" -u selection.py "$dest"
run_audit_stage compare_vc env PATH="$MARINER/bin:$PATH" "$MARINER/bin/Rscript" --vanilla compare_vc.R "$dest"
run_audit_stage match_ranking "$PY" -u match_ranking.py "$dest"
run_audit_stage plot_finest "$PY" -u plot_finest.py "$dest"
