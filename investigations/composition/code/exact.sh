#!/usr/bin/env bash
# investigations/composition/code/exact.sh
# Repeat the atlas tests with all modified calls using the separately audited late-output export.
set -euo pipefail
cd "$(dirname "$0")"/../../..
source code/activate.sh
cd "$ASTRA_ROOT"
d="$RESEARCH/investigations/composition/code"
export JOBLIB_MULTIPROCESSING=0
test -s "$RESEARCH/investigations/counts/results/composition_support.tsv"
prefix=${1:-mixture_mod}
run_mod() {
    local suffix=$1
    shift
    echo "running $prefix $suffix"
    bash "$RESEARCH/code/logrun.sh" "${prefix}_${suffix}" "$PY" -u "$@" --mode mod
}
run_mod lab "$d/panel.py" --stage lab
run_mod markers "$d/markers.py" --stage project
run_mod reference "$d/panel.py" --stage reference
for action in mixtures common_sites stress missing transfer display;do
    run_mod "$action" "$d/$action.py"
done
