#!/usr/bin/env bash
# investigations/tet_reference/code/mapreads.sh
set -euxo pipefail
idx="$WORK/retained/tet_reference/unique40.bin"
bin="$WORK/scratch/tet_reference/map40"
n=$1
shift
for run in "$@";do
  file="$WORK/downloads/tet_reference/$run.prefix"
  out="$WORK/retained/tet_reference/$run.calls"
  test -s "$file"
  sha256sum "$file" "$bin"
  "$bin" "$idx" "$file" "$out.tmp" "$n"
  mv "$out.tmp" "$out"
done
