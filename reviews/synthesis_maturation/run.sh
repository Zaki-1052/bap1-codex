#!/usr/bin/env bash
# reviews/synthesis_maturation/run.sh
set -euo pipefail
here=$(cd "$(dirname "$0")" && pwd)
source "$here/../../code/activate.sh"
export TMPDIR="$WORK/scratch/synthesis_maturation" POLARS_MAX_THREADS=1
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
mkdir -p "$TMPDIR" "$WORK/retained/synthesis_maturation" "$here/logs" "$here/results" "$here/figures"
cd "$here"
tag=$1
shift
[[ "$tag" =~ ^[A-Za-z0-9_]+$ && ! -e "logs/$tag.log" ]]
exec >"logs/$tag.log" 2>&1
trap 'echo "exit=$? $(date -u --iso-8601=seconds)"' EXIT
date -u --iso-8601=seconds
printf 'bash run.sh %q ' "$tag"
printf '%q ' "$@"
printf '\n'
sha256sum code/*.py ../../code/activate.sh run.sh
"$PY" - <<'PY'
import importlib.metadata as m, sys, platform
print(platform.platform(),sys.version)
for k in ('numpy','pandas','scipy','h5py','pyarrow','pysam','matplotlib'):
    print(k,m.version(k))
PY
"$PY" -u "$@"
