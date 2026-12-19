# investigations/polycomb/code/neighborhood.py
"""Aggregate nonoverlapping neighborhoods on the shared 1 kb grid."""
from anchors import *
from measure import BASE
import argparse

# Distance between the centers of 1 kb tiles in kb, including both ends.
# The summit is in tile 0. Absolute distance in base pairs differs by up to 999 bp.
# The nearest ring starts three tiles away, outside the ±2 kb window at all offsets.
RINGS=[(3,5),(6,10),(11,20),(21,50),(51,100),(101,200),(201,500),(501,1000),(11,50)]
def ring_name(a,b):return f'k{a}_{b}'

def aggregate(coords,ts):
    num=len(ts)
    assert np.array_equal(ts.start,np.arange(num)*1000)
    reads=ts[['nref','ncg']].to_numpy()
    cg_cols=ecolumns()
    hcols=[f for a,marks in MARKS.items() for mark in marks for gt in ('ctrl','mut') for f in tracknames(mark,gt,a)]
    assert len(set(hcols))==len(hcols)
    valid=(clean(ts[COLUMNS]).clean & ~overlap_mask(ts,bed(GAPS)) & (ts.end-ts.start==1000)).to_numpy()
    # Leave zero-CpG windows in the chromatin means.
    cov=ts[cg_cols].to_numpy('f8')
    assert np.array_equal(np.isfinite(cov).all(axis=1),ts.ncg.gt(0))
    v=np.c_[np.ones(num),reads,np.nan_to_num(cov)*reads[:,1,None],ts[hcols].to_numpy('f8')]
    v[~valid]=0
    assert np.isfinite(v).all()
    collect=np.vstack([np.zeros(v.shape[1]),np.cumsum(v,axis=0,dtype=float)])
    c=coords.center.to_numpy()//1000
    out=[]
    for low,high in RINGS:
        a,b=low,high+1
        left=collect[(c-a+1).clip(0,num)]-collect[(c-b+1).clip(0,num)]
        right=collect[(c+b).clip(0,num)]-collect[(c+a).clip(0,num)]
        x=left+right
        # Check independently summed values at five positions per chromosome.
        for j in np.linspace(0,len(c)-1,min(5,len(c)),dtype=int):
            alt=np.r_[np.arange(max(0,c[j]-high),max(0,c[j]-low+1)), np.arange(min(num,c[j]+low),min(num,c[j]+high+1))]
            np.testing.assert_allclose(v[alt].sum(axis=0),x[j],rtol=1e-6,atol=1e-6)
        clean_region=np.minimum(left[:,0],right[:,0])>=(b-a)*.7
        nt,nref,ncg=x[:,:3].T
        h=x[:,3+len(cg_cols):].copy()
        h[nt==0]=np.nan
        h=h/np.maximum(nt,1)[:,None]
        dna=x[:,3:3+len(cg_cols)].copy()
        dna[ncg==0]=np.nan
        dna=dna/np.maximum(ncg,1)[:,None]
        tab=pd.DataFrame(np.c_[h,dna],columns=hcols+cg_cols)
        sums=summarize(tab)
        dna_means=cgsummary(tab)
        # Keep sample-level ring measurements at the main distances.
        full=low in [3,6] or (low,high)==(11,50)
        if full:
            retained=hcols+cg_cols
            chosen=[f for f in sums if not f.endswith(('_lm','_lc','_ld','_av'))]
        else:
            retained=[f for f in hcols if f.startswith('adult_me3')]
            chosen=[f for f in sums if f.startswith(('me3_','ac_','ub_','e_me3_','atac_','k36me2_','k36me3_'))]
        name=ring_name(low,high)
        keys=pd.DataFrame(dict(landmark=coords.landmark.values,left_tiles=left[:,0].astype(int),right_tiles=right[:,0].astype(int),
                               adequate=clean_region,nref=nref.astype(int),ncg=ncg.astype(int)))
        merged=pd.concat([keys,tab[retained].astype('f4'),sums[chosen],dna_means],axis=1)
        assert merged.columns.is_unique
        out.append((name,merged))
    return out

def main():
    subsets=[]
    for assay in ALL_ASSAYS:
        panel=pd.read_parquet(RET/f'{assay}_anchor.parquet',use_threads=False)
        subsets.append(panel.loc[panel.eligible,['assay','landmark','chrom','center']])
    all_coords=pd.concat(subsets,ignore_index=True)
    assert all_coords.landmark.is_unique
    stats=[]
    (RET/'rings').mkdir(exist_ok=True)
    for chrom,sub in all_coords.groupby('chrom'):
        x=pd.read_parquet(BASE/'tiles'/f'{chrom}.parquet',use_threads=False)
        assert x.chrom.eq(chrom).all()
        out=aggregate(sub,x)
        for name,table in out:
            assert table.landmark.equals(sub.landmark.reset_index(drop=True))
            table.to_parquet(RET/'rings'/f'{name}_{chrom}.parquet',index=False,compression='zstd')
            stats.append(dict(chrom=chrom,ring=name,n=len(table),adequate=int(table.adequate.sum())))
        print(chrom,len(sub),flush=True)
    write(pd.DataFrame(stats),TAB/'ring_n.tsv')

def read_ring(a=11,b=50,use='training',fields=None):
    if use not in ('holdout','all','training'):raise ValueError(use)
    name=ring_name(a,b)
    files=[RET/'rings'/f'{name}_{chrom}.parquet' for chrom in AUTO
           if use=='all' or (chrom in HOLDOUT)==(use=='holdout')]
    cols=None if fields is None else list(dict.fromkeys(['landmark','adequate',*fields]))
    t=pd.concat([pd.read_parquet(f,columns=cols,use_threads=False) for f in files],ignore_index=True)
    assert t.landmark.is_unique
    return t.set_index('landmark')

def plus_ring(q,a=11,b=50,use='training',fields=None,prefix='f_'):
    x=read_ring(a,b,use,fields)
    assert q.landmark.isin(x.index).all()
    y=x.reindex(q.landmark).reset_index(drop=True)
    return pd.concat([q.reset_index(drop=True),y.add_prefix(prefix)],axis=1)

if __name__=='__main__':
    main()
