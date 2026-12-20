#!/usr/bin/env bash
# synthesis/code/reader.sh
set -euo pipefail
cd "$(dirname "$0")"/..
source ../code/activate.sh
name=$1
shift
[[ "$name" =~ ^[a-zA-Z0-9_-]+$ && ! -e "logs/$name.log" ]]
exec >"logs/$name.log" 2>&1
trap 'echo "exit=$? $(date -u --iso-8601=seconds)"' EXIT
date -u --iso-8601=seconds
printf 'bash code/reader.sh %q ' "$name"
printf '%q ' "$@"
echo
sha256sum code/reader.py code/reader.sh code/reader.html.in ../code/review/reader.py ../code/activate.sh
"$MARINER/bin/python" -Bu code/reader.py "$@"
