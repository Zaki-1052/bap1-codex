#!/usr/bin/env bash
# research/code/logrun.sh
# Run a single command from the workspace, recording its outcome and the executable input hashes.
set -euo pipefail
source "$(dirname "$0")/activate.sh"
cd "$ASTRA_ROOT"
label=$1
shift
log="$RESEARCH/logs/$label.log"
mkdir -p "$(dirname "$log")"
if [[ -e $log ]]; then echo "Log already exists, supply a unique label" >&2; exit 2; fi
exec >"$log" 2>&1
trap 'code=$?; echo "exit $code at $(date -u +%FT%TZ)"' EXIT
date -u +%FT%TZ
printf 'cwd %s\nrun ' "$PWD"
printf '%q ' "$@"; printf '\n'
for f in "$@" ; do
  if [[ -f $f && $f == *research* ]]; then sha256sum "$f"; fi
done
"$@"
