#!/usr/bin/env bash
# synthesis/code/run.sh
set -euo pipefail
cd "$(dirname "$0")"/..
source ../code/activate.sh
export TMPDIR="$WORK/scratch/synthesis"
export JOBLIB_MULTIPROCESSING=0
mkdir -p "$TMPDIR" logs data figures
key=$1
shift
[[ "$key" =~ ^[a-zA-Z0-9_-]+$ && ! -e "logs/$key.log" ]]
exec >"logs/$key.log" 2>&1
trap 'echo "exit=$? $(date -u --iso-8601=seconds)"' EXIT
date -u --iso-8601=seconds
printf 'bash code/run.sh %q ' "$key"
printf '%q ' "$@"
echo
sha256sum code/*.py code/run.sh ../code/activate.sh
"$PY" -B - <<'PY'
import sys
from importlib.metadata import version
print(sys.executable,sys.version)
for k in ['scipy','numpy','pandas','pyarrow','matplotlib','pymupdf']:
    print(k,version(k))
PY
"$PY" -Bu "$@"
