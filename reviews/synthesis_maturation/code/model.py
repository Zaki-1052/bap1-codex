# reviews/synthesis_maturation/code/model.py
"""Shared study definitions. Zero-based half-open mm10 intervals throughout."""
import numpy as np
import pandas as pd
from pathlib import Path
import hashlib, os
import pyarrow as pa
pa.set_cpu_count(1)
pa.set_io_thread_count(1)
R=Path(os.environ['RESEARCH'])
BASE=R/'reviews/synthesis_maturation'
OUT=BASE/'results'
W=Path(os.environ['WORK'])/'retained'
KEEP=W/'synthesis_maturation'
D=R/'investigations/discordance/results'
C=R/'investigations/composition/results'
A=R/'investigations/acquisition/results'
PUB=R/'reviews/mixture_critique/results'
SOURCES=['Granule','Purkinje','Golgi','MLI','MLI_Cdh22','Bergmann','Oligo','Astro','Endo','OPC','PLI','VLMC']
HALVES=['g0','g1']
AGES=['P7','P21']
CHROM=[f'chr{x}' for x in range(1,20)]
BANDS={'core':(0,250),'mid':(1000,2000),'outer':(3000,12500)}
COEFF={'raw_U':('KR','Ac'),'original':('KR','Ac'),'ring':('R_gain','R_below')}
SHIFT=1<<28
REPS=5000
SEED=786881
def read(f):
    return pd.read_csv(f,sep='\t')
def write(x,f):
    if not isinstance(x,pd.DataFrame):x=pd.DataFrame(x)
    assert len(x)>0
    x.to_csv(OUT/f,index=False,sep='\t',float_format='%.11g',na_rep='NA')
    return x
def check(f,digest=None):
    with open(f,'rb') as h:r=hashlib.file_digest(h,'sha256').hexdigest()
    if digest is not None and r!=digest:raise ValueError(f'Identity mismatch for {f}')
    return r
def par(f,**kwargs):return pd.read_parquet(f,use_threads=False,**kwargs)
def definitions():
    panel=par(D/'panel.parquet').set_index('row')
    support=par(D/'support.parquet').set_index('row')
    weights=par(D/'weights.parquet')
    assert panel.index.equals(support.index) and panel.index.is_unique
    use=support.windows
    p=panel[use].copy()
    assert p.clean.all() and len(p)==12871
    assert not ((p.chrom=='chr8')&(p.center+12500>30_000_000)&(p.center-12500<72_000_000)).any()
    assert not ((p.chrom=='chr6')&(p.center+12500>64725000)&(p.center-12500<64735000)).any()
    assert ((p.center-p.start==250)|(p.panel=='ring')).all()
    assert np.all(p.end-p.start==p.width)
    w=weights[weights.row.isin(p.index)].copy()
    assert set(w.row)==set(p.index)
    assert (w.weight>0).all() and not w.duplicated(['row','assignment','comparison']).any()
    grp=['assignment','comparison','group']
    w['w']=w.weight/w.groupby(grp).weight.transform('sum')
    np.testing.assert_allclose(w.groupby(grp).w.sum(),1.)
    assert w.groupby(grp).ngroups==48
    return p,w
def samples():
    d=read(A/'libraries.tsv')
    assert np.array_equal(d.offset,np.arange(16))
    q=read(R/'verification/regions/assignments.tsv').set_index('column')
    assert len(q)==8 and q.index.is_unique
    k=d.set_index('sample_id')
    for label,z in q.iterrows():
        assert label==f'w{z.early_screen}{z.adult_screen}{z.sex}'
        for age in ['P12','adult']:
            for gt in ['control','mutant']:
                r=k.loc[z[f'{age}_{gt}']]
                assert r.stage==age and r.condition==gt and r.sex[0].upper()==z.sex
                if age=='P12':assert int(r.name[-1])!=z.early_screen
                else:assert r.batch!=z.adult_screen
    return d,q
def mask_points(pos,centers):
    b=np.sort(centers)
    return np.searchsorted(b-12500,pos,'right')>np.searchsorted(b+12500,pos,'right')
def aggregate(pos,v,centers):
    """Sum equal-site fractions, irrespective of sequencing depth at different sites."""
    assert (np.diff(pos)>0).all() and len(pos)==v.shape[0] and np.isfinite(v).all()
    out={}
    prefix=np.empty((len(pos)+1,v.shape[1]))
    prefix[0]=0
    np.cumsum(v,axis=0,dtype=np.float64,out=prefix[1:])
    for name,(a,b) in BANDS.items():
        lo,u,vv,hi=pos.searchsorted(np.stack([centers-b,centers-a,centers+a,centers+b]))
        n=(u-lo)+(hi-vv)
        s=prefix[u]-prefix[lo]+prefix[hi]-prefix[vv]
        out[name]=n,np.divide(s,n[:,None],out=np.full_like(s,np.nan),where=n[:,None]>0)
    return out
def profile(pos,raw,p,mask,mode,cols):
    q=aggregate(pos[mask],raw[mask],p.center.to_numpy())
    x={'row':p.index.to_numpy(),'coverage':mode}
    for zone,(n,val) in q.items():
        x[zone+'_n']=n.astype('i4')
        for j,col in enumerate(cols):x[zone+'_'+col]=val[:,j].astype('f4')
    return pd.DataFrame(x)
def point_rates(counts):
    assert counts.shape[-1]==2 and np.all(counts[...,1]>=counts[...,0]) and counts.min()>=0
    v=counts[...,1]
    return np.divide(100.*counts[...,0],v,where=v>0,out=np.full(v.shape,np.nan))
