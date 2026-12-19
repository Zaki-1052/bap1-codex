#!/usr/bin/env bash
# investigations/nanopore/run.sh
set -eo pipefail
source "$(dirname "$0")/activate.sh"
set -u
case "$1" in
  *.py) interpreter="$PY" ;;
  *.R) interpreter="$MARINER/bin/Rscript" ;;
  *) echo "Invoke with script.py or script.R"; exit 1;;
esac
stamp="${LOGNAME_NANO:-${1%.*}}"
{
    date -u
    df -h "$WORK"
    printf 'Command: '; printf '%q ' "$interpreter" "$@"; echo
    /usr/bin/time -v "$interpreter" "$@"
    date -u
} > "logs/$stamp.log" 2>&1
