#!/usr/bin/env bash
# research/reviews/synthesis_partner_check/code/run.sh
set -euo pipefail
cd "$(dirname "$0")"/..
source ../../code/activate.sh
export TMPDIR="$WORK/scratch/synthesis_partner_check"
export JOBLIB_MULTIPROCESSING=0
mkdir -p "$TMPDIR" logs results
tag="$1"
shift
[[ "$tag" =~ ^[[:alnum:]_]+$ && ! -e logs/$tag.log ]]
exec >"logs/$tag.log" 2>&1
trap 'echo "exit=$? $(date -u --iso-8601=seconds)"' EXIT
date -u --iso-8601=seconds
printf 'bash code/run.sh %q ' "$tag"
printf '%q ' "$@"
echo
sha256sum code/* ../../code/activate.sh
"$PY" -B - <<'PY'
import platform,sys,importlib.metadata as m
print(sys.executable,platform.platform(),sys.version)
for p in ['numpy','pandas','scipy','h5py','pyarrow']:
    print(p,m.version(p))
PY
"$PY" -Bu "$@"
