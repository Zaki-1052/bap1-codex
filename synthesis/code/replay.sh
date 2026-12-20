#!/usr/bin/env bash
# synthesis/code/replay.sh
set -euo pipefail
cd "$(dirname "$0")"/..
source ../code/activate.sh
export TMPDIR="$WORK/scratch/synthesis"
mkdir -p "$TMPDIR"
file="logs/$1.log"
test ! -e "$file"
exec >"$file" 2>&1
trap 'echo "exit=$? $(date -u --iso-8601=seconds)"' EXIT
date -u --iso-8601=seconds
printf 'bash code/replay.sh %q\n' "$1"
sha256sum code/label_replay.R code/replay.sh ../code/activate.sh
"$MARINER/bin/Rscript" --vanilla code/label_replay.R
