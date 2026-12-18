# investigations/contacts/code/diagnose_atac.py
"""Identify undefined shares in the last chromosome when masks remove almost all sites."""
from atac_mask import *

masks,_=inputs()
with np.load(CORE/'cg/chr19.npz') as f:
    pos=f['pos'];values=f['rates'];ids=f['sample_id']
ok=np.all(values>=0,axis=(1,2))
pos=pos[ok]
data=values[ok,8:,:]
for tag,reg in masks.items():
    a=~overlaps(pos,reg[reg.chrom=='chr19'])
    b=pos[a]//25000
    n=np.bincount(b)
    for j in range(8):
        vals=np.bincount(b,weights=data[a,j,:].sum(axis=1))
        bad=np.flatnonzero((vals==0)&(n>=10))
        for i in bad: print('chr19',i*25000,(i+1)*25000,tag,ids[8+j],n[i],vals[i])
