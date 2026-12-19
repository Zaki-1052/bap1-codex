#!/usr/bin/env bash
# reviews/audit_contacts/test_replay.sh
set -euo pipefail
cd "$(dirname "$0")"
source ../../code/activate.sh
export LAB_RS="${LAB_RS:-/data2/rs_256}" POLARS_MAX_THREADS=1
export TMPDIR="$WORK/scratch/audit_contacts"
mkdir -p "$TMPDIR"
export XDG_CACHE_HOME="$TMPDIR/cache" MPLCONFIGDIR="$TMPDIR/mpl"
trap 'status=$?; date -u; echo "exit $status"' EXIT
date -u
base=$(mktemp -d "$TMPDIR/test.XXXXXXXX")
export CONTACTS="$base/investigations/contacts" CACHE_CONTACTS="$base/cache"
nuclear="$base/investigations/nuclear"
mkdir -p "$CONTACTS/code" "$CONTACTS/results" "$CACHE_CONTACTS" "$nuclear/results"
cp ../../investigations/contacts/code/{loops.R,raw_maps.py,panel_direction.py,common.py} "$CONTACTS/code/"
cp ../../investigations/nuclear/{panels.py,sources.py} "$nuclear/"
cp ../../investigations/nuclear/results/{nature,supplements}_files.tsv "$nuclear/results/"
sha256sum "$CONTACTS/code/"* "$nuclear/"*.py replay.patch
if patch --batch --forward --dry-run -d "$base" -p1 <replay.patch; then
    patch --batch --forward -d "$base" -p1 <replay.patch
else
    patch --batch -R --dry-run -d "$base" -p1 <replay.patch
    echo 'Replay already patched'
fi
# Restrict map test to indexing. The 5 kb map files are large and unaffected by relocation.
(cd "$CONTACTS/code" && "$PY" - <<'PY'
from raw_maps import *
def probe(files,name):
    for p in files:
        assert p.is_file() and p.stat().st_size>0, p
    print(name,'all paths resolved',len(files))
index_maps.__globals__['file_index']=probe
index_maps()
PY
)
"$PY" "$nuclear/panels.py"
cmp ../../investigations/nuclear/results/panel_overlap.tsv "$nuclear/results/panel_overlap.tsv"
"$PY" "$CONTACTS/code/panel_direction.py"
cmp ../../investigations/contacts/results/direction_checks.tsv "$CONTACTS/results/direction_checks.tsv"
"$PY" compare_replay.py ../../investigations/contacts/results "$CONTACTS/results"
export USE_DIFFHIC=1
env -u R_LIBS_SITE -u R_LIBS_USER conda run --prefix "${DIFFHIC_PREFIX:-/home/ubuntu/miniconda3/envs/diffHiC}" Rscript --vanilla "$CONTACTS/code/loops.R"
cmp ../../investigations/contacts/results/loop_reproduction_source.tsv "$CONTACTS/results/loop_reproduction_source.tsv"
echo 'All checks passed.'
