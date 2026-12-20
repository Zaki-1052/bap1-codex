#!/usr/bin/env bash
# investigations/gene_contacts/code/run.sh
set -euo pipefail
here=$(cd "$(dirname "$0")"/.. && pwd)
cd "$here"
source ../../code/activate.sh
name=$1
shift
[[ "$name" =~ ^[a-zA-Z0-9_-]+$ && ! -f "logs/$name.log" ]]
export JOBLIB_MULTIPROCESSING=0 TMPDIR="$WORK/scratch/gene_contacts"
mkdir -p "$TMPDIR"
exec >"logs/$name.log" 2>&1
trap 'echo "exit=$? $(date -u --iso-8601=seconds)"' EXIT
date -u --iso-8601=seconds
printf 'bash code/run.sh %q ' "$name"
printf '%q ' "$@"
echo
sha256sum code/*.py code/run.sh ../../code/activate.sh
"$PY" -B - <<'PY'
import platform,sys,importlib.metadata as m
print(sys.executable,platform.platform(),sys.version)
for p in ('numpy','pandas','pyarrow','scipy','h5py','matplotlib','scikit-learn'):
    print(p,m.version(p))
PY
"$PY" -Bu "$@"
