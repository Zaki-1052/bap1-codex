# investigations/counts/available.py
"""Audit the precise support change on each population used for the mature mixture test."""
from common import *
from scipy.sparse import load_npz
import sys
sys.path.insert(0,str(R/'investigations/composition/code'))
import common_sites as cs
TARGET=Path(__file__).resolve().parent/'results'
eligible=[]
info=read(TARGET/'aligned.tsv').set_index('chrom')
for c in AUTO:
    f=W/'retained/quant/adult'/f'{c}.npz'
    assert hash_file(f)==info.loc[c,'sha256']
    with np.load(f) as a,np.load(C/f'{c}.npz') as b:
        q=a['raw']
        old=(b['rates']>=0).all(axis=(1,2))
        valid=(q[:,:,2]+q[:,:,3]>0).all(axis=1)
        assert (old&~valid).sum()==info.loc[c,'absent_adult_new']
        eligible.append(valid[old])
used=np.concatenate(eligible)
assert len(used)==len(cs.get_grid())
print('missing',sum(~used),flush=True)
np.save(cs.DEST/'late_export_available.npy',used,allow_pickle=False)
cases=[]
for tag in ['weights','marker_weights']+[v[0] for v in cs.subsets()]:
    w=load_npz(cs.DEST/(tag+'.npz'))
    if tag=='weights':meta=read(cs.TAB/'target_sets.tsv')
    elif tag=='marker_weights':meta=read(cs.TAB/'marker_sets.tsv')
    else:
        d=read(cs.TAB/'shared_dyad_references.tsv')
        meta=d[d.support.eq(tag)&d.type.eq(cs.NAMES[0])]
    assert len(meta)==w.shape[0]
    mass=w@(~used).astype(float)
    print(tag,len(mass),sum(mass>0),np.max(mass))
    cases.append(pd.DataFrame(dict(tag=tag,panel=meta.panel,missing_mass=mass)))
d=pd.concat(cases,ignore_index=True)
write(d,TARGET/'composition_support.tsv')
print(d[d.missing_mass>0].to_string(index=False))
