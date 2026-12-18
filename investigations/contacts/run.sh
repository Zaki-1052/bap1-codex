#!/usr/bin/env bash
# investigations/contacts/run.sh
# Usage: bash run.sh STAGE [RUN_NAME]. See README.md for order and dependencies.
set -euo pipefail
cd "$(dirname "$0")"
source ../../code/activate.sh
export LAB_RS="${LAB_RS:-/data2/rs_256}"
export CONTACTS="$PWD" TMPDIR="$WORK/scratch/contacts" CACHE_CONTACTS="$WORK/retained/contacts"
export MPLCONFIGDIR="$TMPDIR/mpl" XDG_CACHE_HOME="$TMPDIR/cache" JOBLIB_MULTIPROCESSING=0
mkdir -p "$TMPDIR" "$CACHE_CONTACTS" "$MPLCONFIGDIR" "$XDG_CACHE_HOME" results logs figures
stage="${1:?stage required}"
shift
if [[ "$stage" == *.R && "${USE_DIFFHIC:-0}" == "1" ]]; then
    cmd=(env -u R_LIBS_SITE -u R_LIBS_USER conda run --prefix "${DIFFHIC_PREFIX:-/home/ubuntu/miniconda3/envs/diffHiC}" Rscript --vanilla "code/$stage")
elif [[ "$stage" == *.R ]]; then cmd=("$MARINER/bin/Rscript" --vanilla "code/$stage"); else cmd=("$PY" -B -u "code/$stage.py"); fi
tag="${1:-main}"
if (( $# > 0 )); then shift; fi
log="logs/${stage%.*}-$tag.log"
if [[ -e "$log" ]]; then echo "Log $log exists. Supply a new RUN_NAME."; exit 1; fi
exec > "$log" 2>&1
trap 'status=$?; printf "\nfinished "; date -u; echo "exit $status"' EXIT
date -u
printf 'cd %q\n' "$PWD"
printf 'REPOS=%q LAB_RS=%q CACHE_CONTACTS=%q\n' "$REPOS" "$LAB_RS" "$CACHE_CONTACTS"
printf '%q ' "${cmd[@]}" "$@"
printf '\n'
sha256sum "code/"*.py "code/"*.R run.sh
"${cmd[@]}" "$@"
