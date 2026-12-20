# investigations/discordance/code/activity_inputs.py
"""Independent collection measurements for the noise sensitivity. Only archived inputs."""
from pathlib import Path
from collections import namedtuple
import hashlib

import numpy as np
import pandas as pd

HERE=Path(__file__).resolve().parents[1]
ROOT=HERE.parents[1]
TAB=HERE/'results'
CONTACT=ROOT/'investigations/contacts/results'
BIO=ROOT/'investigations/rna/tables/public_rnaseq_biology.tsv'
LABEL={'adult_ub':'U','P12_ub':'u','adult_ac':'A','P12_ac':'a','adult_atac':'O'}
GRID=['chrom','start']
BANDS=['core','mid','outer']
Sample=namedtuple('Sample','name day pair')
INPUTS=set()


def table(p):
    INPUTS.add(p)
    if p.suffix=='.parquet':
        return pd.read_parquet(p,use_threads=False)
    return pd.read_csv(p,sep='\t')


def manifest():
    q=[]
    for p in sorted(INPUTS):
        with open(p,'rb') as f:
            q.append([p.relative_to(ROOT),p.stat().st_size,hashlib.file_digest(f,'sha256').hexdigest()])
    return pd.DataFrame(q,columns=['file','bytes','sha256'])


def metadata():
    m=table(TAB/'marks.tsv').set_index('name')
    qc=table(TAB/'marks_qc.tsv').set_index('name')
    assert m.index.equals(qc.index)
    m['lib']=qc.readable
    m['arm']=m.stage+'_'+m.mark
    m=m[m.main & m.arm.isin(LABEL)].copy()
    assert m.kind.eq('count').all() and m.lib.gt(0).all()
    assert m.groupby('arm').collection.nunique().to_dict()=={
        'P12_ac':2,'P12_ub':2,'adult_ac':3,'adult_ub':4,'adult_atac':2}
    return m


def chromatin(matrix,meta):
    blocks={}
    for k,df in meta.groupby('arm'):
        # Work on a log scale per library, before averaging. Fixed library multipliers
        # applied to offset counts then add only constants, removed with the intercept.
        x=np.log2((matrix[df.index].to_numpy('f8')+.5)*1e6/df.lib.to_numpy())
        for d,g in df.groupby('collection'):
            v=[x[:,df.index.get_indexer(g.index[g['gt'].eq(gt)])] for gt in ['ctrl','mut']]
            assert v[0].shape==v[1].shape and v[0].shape[1]>0
            blocks[LABEL[k],d,'0']=np.column_stack([a.mean(1) for a in v])
    return blocks


def rna(t):
    obs=table(CONTACT/'rna_bin_logcpm.tsv.gz')
    assert obs[GRID].equals(t[GRID]) and len(obs)==87797
    bios=table(BIO).set_index('public_name')
    dates={}
    for j in range(1,8):
        names=[f'RNAseqLate{g}{j}' for g in ('Ctrl','Mut')]
        r=bios.loc[names]
        assert r.condition.tolist()==['ctrl','mut'] and r.stage.eq('adult').all()
        assert r[['sex','age_days','collection_date']].nunique().eq(1).all()
        dates['R',r.collection_date.iloc[0],str(j)]=obs[names].to_numpy('f8')
    a=np.mean(list(dates.values()),axis=0)
    np.testing.assert_allclose(a[:,1]-a[:,0],t.cov_change,atol=1e-7)
    assert len(set(d[1] for d in dates))==2
    return dates


def cells(blocks,rna_by_pair):
    # Main estimand uses equal weight per date for every assay. A sensitivity
    # uses matched RNA pairs for within-RNA products, excluding the identical pair.
    keys={}
    for (label,d,j),x in blocks.items():
        key=Sample(label,d,j if rna_by_pair and label.endswith('R') else '0')
        keys.setdefault(key,[]).append(x)
    return {k:np.mean(v,axis=0) for k,v in keys.items()}


def design(blocks,baseline='mid',rna_by_pair=False):
    data={}
    for key,v in cells(blocks,rna_by_pair).items():
        data[key]=v[:,1]-v[:,0]
        data[Sample(key.name+'_L',key.day,key.pair)]=v.mean(axis=1) if baseline=='mid' else v[:,0]
    return pd.DataFrame(data)


def neighbor(records,obs,extent=100000):
    """Within 100 kb in either direction, omitting the focal bin, on the usable grid."""
    keys=[k for k in records if k[0] in ['A','O','R','a']]
    x=np.concatenate([records[k] for k in keys],axis=1)
    avg=np.zeros_like(x)
    count=np.zeros(len(x),int)
    for _,ix in obs.groupby('chrom',sort=False).indices.items():
        p=obs.start.to_numpy()[ix]
        assert (np.diff(p)>0).all()
        c=np.vstack([np.zeros(x.shape[1]),np.cumsum(x[ix],axis=0)])
        lo,hi=p.searchsorted(p-extent),p.searchsorted(p+extent,'right')
        count[ix]=hi-lo-1
        avg[ix]=(c[hi]-c[lo]-x[ix])/np.maximum(1,count[ix,None])
    n={('nb'+name,d,j):avg[:,i*2:i*2+2] for i,(name,d,j) in enumerate(keys)}
    return n,count


def bins():
    d=table(TAB/'regional.parquet')
    g=table(TAB/'grid_counts.parquet')
    m=metadata()
    grid=d[GRID].merge(g,on=GRID,validate='one_to_one',how='left')
    assert d[GRID].equals(grid[GRID])
    records=chromatin(grid,m)
    for k,label in LABEL.items():
        v=np.stack([a for (c,_,_),a in records.items() if c==label])
        np.testing.assert_allclose((v[:,:,1]-v[:,:,0]).mean(0),d[k+'_raw'],atol=1e-9)
        np.testing.assert_allclose(v.mean((0,2)),d[k+'_level'],atol=1e-9)
    records.update(rna(d))
    records={k:x[d.valid] for k,x in records.items()}
    d=d[d.valid].reset_index(drop=True)
    assert len(d)==86553
    nb,d['neighbors']=neighbor(records,d)
    records.update(nb)
    y=d[['adult_T','adult_share','all_CAC_diff','all_CC_diff','adult_T_1','adult_T_2']].copy()
    y.columns=['T','f','CAC','CC','batch1','batch2']
    return d,records,y


def elements():
    d=table(TAB/'panel.parquet').set_index('row')
    ok=table(TAB/'support.parquet').set_index('row')
    assert d.index.equals(ok.index)
    d=d.loc[ok.main].copy()
    assert len(d)==13221 and d.panel.eq('element').all()
    m=metadata()
    records=chromatin(table(TAB/'chromatin_full.parquet').set_index('row').loc[d.index],m)
    out={}
    adjust={}
    z=pd.DataFrame(dict(logwidth=np.log(d.width),prom=d.prom,island=d.island,
                         npeak=np.log1p(d.active25),natac=np.log1p(d.n_atac)),index=d.index)
    for band in BANDS:
        dna=table(TAB/f'dna_{band}.parquet').set_index('row').loc[d.index]
        z[band+'_cpg']=np.log1p(dna.nref)
        z[band+'_gc']=(dna.nG+dna.nC)/dna.width
        z[band+'_observed']=dna.nCG/dna.nref
        z[band+'_visible']=dna.readable/dna.width
        for j in ('CAC','CC'):
            out[j+'_'+band]=(dna[j+'_mut']-dna[j+'_ctrl']).to_numpy()
        for i,sel in enumerate([[0,1,2,3],[0,2],[1,3]]):
            both=[dna[[f'T{k+a}' for k in sel]].mean(axis=1) for a in (8,12)]
            out[('T' if i==0 else f'batch{i}')+'_'+band]=(both[1]-both[0]).to_numpy()
            if i==0:
                continue
            for age,offset in [('P',0),('B',8)]:
                for chem in 'TH':
                    col=age+str(i)+'_'+chem+'_'+band
                    adjust[col]=dna[[f'{chem}{k+offset}' for k in sel]].mean(axis=1)
                    if chem=='T':
                        adjust[col+'2']=adjust[col]**2
    for key in ['CAC','CC','T','batch1','batch2']:
        out[key+'_shape']=out[key+'_core']-out[key+'_outer']
    return (d.reset_index(drop=True),records,pd.DataFrame(out),z.reset_index(drop=True),
            pd.DataFrame(adjust).reset_index(drop=True))
