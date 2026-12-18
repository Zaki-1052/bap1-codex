#!/bin/bash
# investigations/cell_identity/sum.sh
set -euo pipefail
date -u
"$PY" group.py
tar -Oxzf "$WORK/downloads/cell_identity/GSE165371_cb_adult_mouse.tar.gz" cb_adult_mouse.mtx.gz | gzip -dc | "$TMPDIR/aggregate" "$TMPDIR/key" "$TMPDIR/agg" "$TMPDIR/observed"
cmp "$TMPDIR/expected" "$TMPDIR/observed"
echo "Verified nGene and nUMI for all 611034 nuclei"
date -u
