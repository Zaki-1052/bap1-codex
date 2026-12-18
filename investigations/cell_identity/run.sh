#!/bin/bash
# investigations/cell_identity/run.sh
set -euo pipefail
for name in "$@"; do
  out=logs/$name.log
  [ ! -e "$out" ] || cp "$out" "logs/${name}_$(find logs -name "${name}_*.log" | wc -l).log"
  {
    date -u
    sha256sum "$name.py"
    "$PY" --version
    echo "$PY $name.py"
    "$PY" -u "$name.py" || { status=$?; echo "status $status"; exit "$status"; }
    date -u
    echo "status 0"
  } > "$out" 2>&1
done
