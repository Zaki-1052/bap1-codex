#!/usr/bin/env bash
# investigations/state_mixture/code/run.sh
# Run from any directory. Each attempt receives a new diagnostic log.
set -euo pipefail
source "$(dirname "${BASH_SOURCE[0]}")"/environment.sh
cd "$MIX"
stage=${1:?supply a script name including suffix}
shift
stem=${stage%.*}
case "$stage" in
    *.py) invoke=("$PY" -u "code/$stage" "$@") ;;
    *.R) invoke=("$MARINER/bin/Rscript" --vanilla "code/$stage" "$@") ;;
    *) exit 2 ;;
esac
attempt=1
while test -e "logs/${stem}_$attempt.log"
do
    attempt=$((attempt+1))
done
log="$MIX/logs/${stem}_$attempt.log"
echo "$log"
(
    trap 'echo "exit $? at $(date -u +%FT%TZ)"' EXIT
    date -u +%FT%TZ
    echo "pwd=$MIX  work=$WORK"
    df -h "$WORK"
    sha256sum code/*
    echo "stage script(s) current at launch"
    printf '%q ' "${invoke[@]}"
    echo
    # Do not overcommit on the shared research machine.
    ulimit -v 18350080
    "${invoke[@]}"
) >"$log" 2>&1
tail -n 5 "$log"
