#!/usr/bin/env bash
# investigations/discordance/code/run.sh
# Run one stage and retain an unambiguous log, including errors.
set -euo pipefail
DIR=$(cd "$(dirname "$0")"/.. && pwd)
source "$DIR/../../code/activate.sh"
cd "$DIR"
export TMPDIR="$WORK/scratch/discordance" POLARS_MAX_THREADS=1
mkdir -p "$TMPDIR" "$WORK/retained/discordance" logs results figures
id="$1"
shift
[[ "$id" =~ ^[a-zA-Z0-9_-]+$ && ! -f "logs/$id.log" ]]
exec >"logs/$id.log" 2>&1
trap 'echo "exit=$? $(date -u --iso-8601=seconds)"' EXIT
date -u --iso-8601=seconds
printf 'bash code/run.sh %q ' "$id"
printf '%q ' "$@"
printf '\n'
sha256sum code/*.py code/run.sh ../../code/activate.sh
"$PY" - <<'PY'
import sys,platform,importlib.metadata as m
print(platform.platform(),sys.version)
for pkg in ('pandas','numpy','scipy','scikit-learn','pyBigWig','h5py','pyarrow','pysam','matplotlib'):
    print(pkg,m.version(pkg))
PY
"$PY" -u "$@"
