#!/usr/bin/env bash
# investigations/state_mixture/code/rebuild.sh
# Execute after upstream source preparation. Each stage gets a separate unique log.
set -euo pipefail
base=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
run_state_stage() {
    bash "$base/run.sh" "$@"
}
case "${1:?choose full or figures}" in
    full)
        run_state_stage audit.py
        run_state_stage count.py
        run_state_stage fine.R
        run_state_stage panels.py
        run_state_stage source.py
        run_state_stage scope.py
        run_state_stage recurrence.py
        run_state_stage audit_response.py
        run_state_stage exchanges.py
        run_state_stage feasible.py
        run_state_stage diagnose.py
        for series in main sensitivity
        do
            for arm in F M both
            do
                run_state_stage bounds.py "$series" "$arm"
            done
        done
        run_state_stage joint.py
        run_state_stage empirical.py
        run_state_stage marker_caps.py
        for kind in reference control sensitivity
        do
            run_state_stage match.py "$kind"
        done
        run_state_stage heldout.py
        run_state_stage projection.py
        run_state_stage paired_lp.py primary
        run_state_stage paired_lp.py sensitivity
        run_state_stage calibration.py
        run_state_stage certify.py
        run_state_stage age.py
        run_state_stage age_direct.py
        run_state_stage refit.py
        run_state_stage distant.py
        run_state_stage witness.py
        run_state_stage cell_design.py
        run_state_stage cell_profiles.R
        run_state_stage cell_recheck.py
        run_state_stage anchor_matrix.R
        run_state_stage precision.py
        run_state_stage opposite.py
        run_state_stage crossed.py
        run_state_stage recovery.py
        run_state_stage figures.py
        run_state_stage counterfigure.py
        run_state_stage verify.py
        ;;
    figures)
        run_state_stage figures.py
        run_state_stage counterfigure.py
        ;;
    *) echo "Choose full or figures" >&2; exit 2 ;;
esac
