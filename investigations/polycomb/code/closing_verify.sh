#!/usr/bin/env bash
# investigations/polycomb/code/closing_verify.sh
# Parse all study programs or update derived indexes after the last logged
# run exits. Use a .txt transcript so that no job inventories itself as open.
set -euo pipefail
source "$(dirname "$0")/env.sh"
cd "$ASTRA_ROOT"
label=${1:?fresh log label}
mode=${2:?syntax or close}
[[ $label =~ ^[A-Za-z0-9_]+$ && $mode =~ ^(syntax|close)$ ]] || exit 2
dest="$PC/logs/$label.txt"
[[ ! -e $dest ]] || { echo "Use a fresh label" >&2; exit 2; }
exec >"$dest" 2>&1
trap 'code=$?; echo "exit $code at $(date -u +%FT%TZ)"' EXIT
date -u +%FT%TZ
printf 'cwd %s\ncommand bash %q %q %q\n' "$PWD" "$PC/code/closing_verify.sh" "$label" "$mode"
sha256sum "$PC"/code/*.*
if [[ $mode == syntax ]]; then
    shells=("$PC"/code/*.sh)
    for f in "${shells[@]}"; do bash -n "$f"; done
    echo "Shell scripts parsed: ${#shells[@]}"
    "$PY" - <<'PY'
import ast
import os
from pathlib import Path
directory=Path(os.environ['PC'])/'code'
sources=list(directory.glob('*.py'))
for f in sources:
    ast.parse(f.read_text(),filename=str(f))
print('Python scripts parsed:',len(sources))
PY
    "$MARINER/bin/Rscript" --vanilla - <<'R'
sources <- list.files(file.path(Sys.getenv("PC"),"code"),pattern="[.]R$",full.names=TRUE)
for (p in sources) parse(file=p,keep.source=FALSE)
cat("R scripts parsed:",length(sources),"\n")
R
    # Test just the mkdir and cd operations of the corrected Shipman step.
    # The study's public inputs are already present. Do not transfer files.
    trial=$(mktemp -d "$TMPDIR/check_directory_XXXXXX")
    (
        export PCWORK="$trial"
        line=$(grep -F -x 'mkdir -p "$PCWORK/assay_controls"' "$PC/code/shipman_sources.sh")
        next=$(grep -F -x 'cd "$PCWORK/assay_controls"' "$PC/code/shipman_sources.sh")
        printf 'set -eu\n%s\n%s\ntest "$PWD" = "$PCWORK/assay_controls"\n' "$line" "$next" | bash
    )
    rmdir "$trial/assay_controls" "$trial"
    echo 'Private output directory test passed'
else
    "$PY" -u "$PC/code/ledger.py" preview
    "$PY" -u "$PC/code/record_check.py"
    "$PY" -u "$PC/code/protocol_check.py"
    for file in unresolved_links links_for_review; do
        [[ $(wc -l < "$PC/results/records/$file.tsv") == 1 ]]
    done
    echo 'Derived indexes updated after all logged jobs exited'
fi
