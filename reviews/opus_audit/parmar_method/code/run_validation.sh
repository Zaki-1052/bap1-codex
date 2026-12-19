#!/bin/bash
# research/reviews/opus_audit/parmar_method/code/run_validation.sh
# computeMatrix 3.5.6 (lab parameters, -p 1) on the validation sample, then
# fast_tally.py on the same BED, then a per-cell comparison of the two.
set -euo pipefail
S=/data2/codex/work/scratch/opus_audit/parmar_method/val
CODE=/data2/codex/research/reviews/opus_audit/parmar_method/code
PY=/data2/codex/work/environments/astra/bin/python
export MPLCONFIGDIR=/data2/codex/work/scratch/opus_audit/parmar_method/mpl TMPDIR=/data2/codex/work/scratch/opus_audit/parmar_method/tmp
T=/data/rs_256/genomewide_plots; tracks=""
for g in Ctrl Mut; do for i in 1 2 3 4 5 6; do tracks="$tracks $T/H2AK119ub${g}${i}.bw"; done; done
echo "start $(date -u +%FT%TZ)"
mkdir -p $S/cm
/home/ubuntu/miniconda3/envs/deeptools_env/bin/computeMatrix scale-regions -p 1 -R $S/val_all.bed -S $tracks \
  --upstream 0 --downstream 0 --regionBodyLength 20000 -o $S/cm/chunk_0.mat.gz --missingDataAsZero --skipZeros
cp $S/val_all.bed $S/cm/chunk_0
for k in 1 2 3; do ln -sf chunk_0.mat.gz $S/cm/chunk_$k.mat.gz; done   # tally_matrix.py expects 4 chunks; rows of chunk 0 are used
$PY -I $CODE/tally_matrix.py $S/cm $S/cm/out
$PY -I $CODE/fast_tally.py $S/val_all.bed $S/fast.tsv.gz
$PY -I - <<PYEOF
import pandas as pd, numpy as np
a=pd.read_csv('$S/cm/out_sums.tsv.gz',sep='\t')
a=a.iloc[:len(a)//4]
b=pd.read_csv('$S/fast.tsv.gz',sep='\t')
a['key']=a.chrom+':'+a.start.astype(str)+'-'+a.end.astype(str); b['key']=b.chrom+':'+b.start.astype(str)+'-'+b.end.astype(str)
m=a.merge(b,on='key',suffixes=('_cm','_fast'))
L=[c for c in b.columns if c.startswith('H2AK')]
rel=np.abs(m[[c+'_cm' for c in L]].values-m[[c+'_fast' for c in L]].values)/np.maximum(m[[c+'_fast' for c in L]].values,1e-12)
print('regions computeMatrix', len(a), 'fast', len(b), 'matched', len(m))
print('max relative difference over', rel.size, 'cells:', rel.max(), '; median', np.median(rel))
PYEOF
echo "end $(date -u +%FT%TZ)"
