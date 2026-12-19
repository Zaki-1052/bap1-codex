#!/usr/bin/env bash
# investigations/polycomb/code/log.sh
# Record exact invocation, exit status and code snapshot for one polycomb stage.
set -euo pipefail
source "$(dirname "$0")/env.sh"
cd "$ASTRA_ROOT"
label=$1
shift
log="$PC/logs/$label.log"
if [[ -e $log ]]; then echo "Use a new log label" >&2; exit 2; fi
exec >"$log" 2>&1
trap 'code=$?; echo "exit $code at $(date -u +%FT%TZ)"' EXIT
date -u +%FT%TZ
printf 'cwd %s\nrun ' "$PWD"
printf '%q ' "$@"; printf '\n'
sha256sum "$PC"/code/*.* "$RESEARCH"/code/core/{common,measure,regions,track_catalog}.py
"$@"
