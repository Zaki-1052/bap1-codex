#!/usr/bin/env bash
# investigations/tet_reference/code/postprocess.sh
# Run after all six normalized libraries have been verified. Keep one CPU.
set -euo pipefail
base="$RESEARCH/investigations/tet_reference/code"
run_tet_post(){
    local label=$1 file=$2
    shift 2
    echo "start $label $(date -u +%FT%TZ)"
    bash "$RESEARCH/code/logrun.sh" "../investigations/tet_reference/logs/${label}${SUMMARY_TAG:-}" "$PY" -u "$base/$file.py" "$@"
    tail -n 1 "$base/../logs/${label}${SUMMARY_TAG:-}.log"
}
run_tet_post region_wt2 same_regions --control WT2
run_tet_post region_both same_regions
run_tet_post test_direct_final test_direct
run_tet_post technical_both technical
run_tet_post technical_wt2 technical --control WT2
run_tet_post chemistry_wt2 chemistry --control WT2
run_tet_post chemistry_both chemistry
run_tet_post quality_all quality_summary
run_tet_post wt2_bias library_bias WT2
run_tet_post full_qc full_qc
run_tet_post reconcile reconcile
run_tet_post direct_final direct
run_tet_post direct_summary_final direct_summary
run_tet_post verify_direct_final verify_direct
