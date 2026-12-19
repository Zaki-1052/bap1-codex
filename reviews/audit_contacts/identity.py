# reviews/audit_contacts/identity.py
"""Compare sample-specific residuals of the old VC and new raw 3x3 counts."""
from check_h5 import *
def residual(log_counts):
    # Remove every candidate's genotype-specific mean, then center columns.
    x=log_counts.reshape(len(log_counts),2,3)
    x=(x-x.mean(axis=2,keepdims=True)).reshape(len(log_counts),6)
    return x-x.mean(axis=0)
rows=[]
for age,tag in [('adult','250402-late_outputs'),('P13','250831-early_outputs')]:
    for k in [5,10,25]:
        label=out/f'{age}_{k}kb_observed.tsv.gz'
        v=pd.read_table(source(label))
        folder=base/tag/f'res_{k}kb'
        idx=pd.read_table(source(folder/'06_counts_matrix.tsv'),index_col=0).index.get_indexer(v.old_id)
        assert (idx>=0).all()
        with h5py.File(source(folder/'05_extractedassays.h5'),'r') as f:
            paths=[]
            f.visititems(lambda name,obj:paths.append(name) if isinstance(obj,h5py.Dataset) and obj.ndim==4 else None)
            assert len(paths)==1
            a=f[paths[0]][:].transpose(2,3,0,1)
        old=np.nansum(a[:,idx,1:4,1:4],axis=(2,3),dtype=np.float64).T
        new=v[samples].to_numpy(float)
        assert new.shape==old.shape and (old>=0).all()
        c=np.corrcoef(residual(np.log1p(old)).T,residual(np.log1p(new)).T)[:6,6:]
        print(age,k,len(v),'old VC -> raw candidate residual correlation')
        print(c.round(3))
        for i,s in enumerate(samples):
            for j,t in enumerate(samples):
                rows.append(dict(age=age,kb=k,n=len(v),old=s,new=t,r=c[i,j],same=s==t))
r=pd.DataFrame(rows)
print(r.groupby('same').r.agg(['min','max']))
r.to_csv(out/'identity.tsv',sep='\t',index=False)
