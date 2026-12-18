# investigations/architecture/code/check_region.py
"""Investigate a missing common-coverage bin and differences by library."""
from common import *
rows=[]
for chrom,center in [('chr5',132),('chr17',55)]:
    with np.load(WORK/'retained/cg'/f'{chrom}.npz') as f:
        r=f['rates'][:,:,0]
        p=f['pos'];samples=f['sample_id']
        for k in range(center*10-20,center*10+20):
            a,b=np.searchsorted(p,[100000*k,100000*(k+1)])
            use=r[a:b]>=0
            rows.append([chrom,100000*k,100000*(k+1),b-a,use.all(1).sum(),*use.sum(0)])
d=pd.DataFrame(rows,columns=['chrom','start','end','n_ref','n_common',*samples])
print(d[d.n_common<100].to_string(index=False))
write(d,'low_coverage.tsv')
