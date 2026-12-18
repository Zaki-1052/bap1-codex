#!/bin/bash
# investigations/cell_identity/targeted.sh
# Independently extract sparse exact per-nucleus counts for carryover checks.
set -euo pipefail
date -u
"$PY" - <<'PY'
from reference import *
z=pd.read_table(OUT/'cluster_umi.tsv.gz',index_col='gene')
d=pd.read_table(OUT/'cluster_det.tsv.gz',index_col='gene')
r=z.UBC/z.sum(axis=1)
y=r[(d.UBC>=350)&(r>=.45)]
genes=y.index.tolist()+['Eomes','Gabra6','Hcrtr2']
print(genes)
(TMP/'targets').write_text(''.join(f'{z.index.get_loc(gene)+1} {gene}\n' for gene in genes))
PY
tar -Oxzf "$WORK/downloads/cell_identity/GSE165371_cb_adult_mouse.tar.gz" cb_adult_mouse.mtx.gz | gzip -dc | LC_ALL=C awk 'NR==FNR {m[$1]=$2;next} $1 in m {print m[$1],$2,$3}' "$TMPDIR/targets" - > "$TMPDIR/cells"
wc -l "$TMPDIR/cells"
date -u
