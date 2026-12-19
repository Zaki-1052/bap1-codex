# reviews/gu_critique/transfer.py
"""Predict genomic patterns using a foreign positive control from other genotypes."""
from collect import HERE,SEQ,KEEP,META,SORTED,WHOLE,read,write,hash_file,pd,np
import argparse

GENOS=['WT','3a1KO','3a2KO','3a1dN']
assert hash_file(KEEP/'profiles.npz')==read(SEQ/'profile_hash.tsv').sha256.item()
with np.load(KEEP/'profiles.npz') as src:
    WORD=src['words']
    RC=src['complement']
    k=list(src['labels']).index('TM')
    assert src['styles'][0]=='primary' and src['styles'][-2]=='forward'
    TM=src['profiles'][0,:,k]
    STRAND=src['profiles'][-2,:,k]
    T2=src['profiles'][list(src['styles']).index('tet2'),:,k]
assert all(w[3:5]=='CG' and WORD[r]==w[::-1].translate(str.maketrans('ACGT','TGCA')) for w,r in zip(WORD,RC))
KEY={k:np.array([w[(8-k)//2:(8+k)//2] for w in WORD]) for k in (4,6,8)}


def source(tag):
    return HERE/"heldout.tsv.gz" if tag=="heldout" else SEQ/f"gu_positive_{tag}.tsv.gz"


def controls(tag):
    d=read(source(tag)).query('material=="neurons"').copy()
    assert d.run.nunique()==8
    assert np.array_equal(np.minimum(d.context,RC[d.context]),d.dyad_context)
    np.testing.assert_allclose(d.TM,STRAND[d.context],atol=1e-8)
    return d


def recovery(d,k,exclude,mask):
    keep=~d.genotype.isin(exclude)
    if mask:keep&=~d.dyad.between(216,328)
    doc=d[keep].copy()
    doc['word']=KEY[k][doc.context]
    by=doc.groupby('word')[['kept','opportunities']].sum()
    rates=(100*by.kept/by.opportunities).reindex(KEY[k]).to_numpy()
    assert np.array_equal(np.isfinite(rates),np.isfinite(rates[RC]))
    return rates


def weighted(x,y,w,adj):
    z=np.column_stack([x,y])
    if adj.shape[1]:
        z=z-adj@np.linalg.lstsq(adj*np.sqrt(w[:,None]),z*np.sqrt(w[:,None]),rcond=None)[0]
    m=z.T@(w[:,None]*z)
    return m[0,1]/np.sqrt(m[0,0]*m[1,1]),m[0,1]/m[0,0]


def fit(ids,n,rates,outcome,strand,metadata):
    """Regress observed *context means*, weighting each by genomic site count.

    For strand data, maintain a fixed strand sign across all observations of
    a context. Effectively double each row with inverted signs, no intercept.
    """
    assert np.isfinite(n).all() and min(n)>0
    keep=np.isfinite(rates[ids])
    i=ids[keep]
    u=RC[i]
    w=n[keep]
    y=outcome[keep]
    # Weight by genomic sites and collapse over 8mer reverse complements.
    sign=np.where((i>u)&strand,-1.,1.)
    metric=np.minimum(i,u)
    can,idx=np.unique(metric,return_inverse=True)
    wt=np.bincount(idx,weights=w)
    means=np.bincount(idx,weights=w*y*sign)/wt
    inv=RC[can]
    if strand:
        x=rates[can]-rates[inv]
        t=STRAND[can]-STRAND[inv]
        q=STRAND[can]**2-STRAND[inv]**2
        raw=np.empty((len(x),0))
        adj=np.column_stack([t,q])
    else:
        x=(rates[can]+rates[inv])/2
        raw=np.ones((len(x),1))
        adj=np.column_stack([raw,TM[can],TM[can]**2,T2[can],T2[can]**2])
    r,b=weighted(x,means,wt,raw)
    rp,bp=weighted(x,means,wt,adj)
    v=dict(**metadata,n_all=n.sum(),n=wt.sum(),canon8=len(can),r=r,b=b,partial_r=rp,partial_b=bp)
    return v


def summarize_grid(d,grid):
    results=[];bins=[];curves=[]
    for name,g in grid.groupby('panel'):
        i=g.context_id.to_numpy()
        n=g.n.to_numpy()
        assert np.array_equal(g.sequence,WORD[i])
        v=g[WHOLE+SORTED].to_numpy()/n[:,None]
        q=v.reshape(-1,2,4,2)
        assert (v>=0).all() and (v<=100.0001).all()
        means=q.mean(axis=3)
        for k,mask in [(4,False),(6,False),(8,False),(6,True)]:
            r=recovery(d,k,['WT'],mask)
            for key,y in [('whole',means[:,0,0]),('sorted',means[:,1,0]),('gap',means[:,1,0]-means[:,0,0])]:
                results.append(fit(i,n,r,y,False,dict(panel=name,k=k,mask=mask,quantity=key)))
            if k!=6 or mask:continue
            # Collapse into reverse-complement pairs of 6mers.
            fam=np.where(KEY[k]<=KEY[k][RC],KEY[k],KEY[k][RC])
            tmp=pd.DataFrame(dict(word=fam[i],n=n,whole=g[WHOLE[:2]].mean(axis=1),
                                sorted=g[SORTED[:2]].mean(axis=1),puc=(r[i]+r[RC[i]])/2,TM=TM[i]))
            z=tmp.groupby('word').agg(dict(n='sum',whole='sum',sorted='sum',puc='first',TM='first'))
            z['whole']/=z.n
            z['sorted']/=z.n
            z['gap']=z['sorted']-z.whole
            curves.append(z.reset_index().assign(panel=name))
        # Cross-genotype spike weights. For all contrasts we hold out WT and
        # that mutant. Use equal numbers of contexts per bin, not equal reads.
        for j,gtype in enumerate(GENOS[1:],1):
            r=recovery(d,6,['WT',gtype],False)
            avg=(r+r[RC])/2
            context=pd.Series(avg,index=fam).dropna().groupby(level=0).first()
            quartiles=pd.qcut(context,4,labels=False)
            labels=quartiles.reindex(fam[i]).to_numpy()
            for key,keep in [('all',np.ones(len(i),dtype=bool)),('supported',np.isfinite(labels)),
                             ('missing',np.isnan(labels))]+[(f'Q{v+1}',labels==v) for v in range(4)]:
                wt=n[keep]
                assert wt.sum()>0
                a=np.average(q[keep],axis=0,weights=wt)
                delta=a[:,j,:].mean(axis=1)-a[:,0,:].mean(axis=1)
                for m,group in enumerate(['whole','sorted']):
                    pairs=a[m,j,:,None]-a[m,0,None,:]
                    bins.append(dict(panel=name,geno=gtype,material=group,bin=key,n=wt.sum(),six=len(set(fam[i[keep]])),
                                    spike=np.average(avg[i[keep]],weights=wt),wt=a[m,0,:].mean(),ko=a[m,j,:].mean(),
                                    delta=delta[m],pair_min=pairs.min(),pair_max=pairs.max()))
    return pd.DataFrame(results),pd.DataFrame(bins),pd.concat(curves,ignore_index=True)


def strand_check(d):
    raw=read(HERE/'mouse.tsv.gz')
    s=raw.groupby(['run','context_id'])[['n','plus','minus']].sum().reset_index()
    results=[]
    for row in META.itertuples():
        g=s[s.run==row.run]
        i=g.context_id.to_numpy()
        n=g.n.to_numpy()
        y=(g.plus-g.minus).to_numpy()/n
        for k,mask in [(4,False),(6,False),(8,False),(6,True)]:
            r=recovery(d,k,[row.genotype],mask)
            result=fit(i,n,r,y,True,dict(run=row.run,geno=row.genotype,material=row.material,k=k,mask=mask))
            results.append(result)
    return pd.DataFrame(results)


def main():
    p=argparse.ArgumentParser()
    p.add_argument('tag',choices=['quarter','heldout','final','late'])
    p.add_argument('--strand',action='store_true')
    args=p.parse_args()
    tag=args.tag
    d=controls(tag)
    grid=read(SEQ/'gu_genomic_contexts.tsv.gz')
    print('inputs',tag,hash_file(source(tag)),hash_file(SEQ/'gu_genomic_contexts.tsv.gz'))
    stats,bins,curves=summarize_grid(d,grid)
    for name,tbl in [('context_fits',stats),('genotype_bins',bins),('sixmers',curves)]:
        write(tbl,HERE/f'{name}_{tag}.tsv',float_format='%.9g')
    print(stats.query('quantity=="gap"').round(3).to_string(index=False))
    print(bins.query('panel in ["all","constitutive"] and bin in ["all","Q1","Q4"]').round(3).to_string(index=False))
    if args.strand:
        z=strand_check(d)
        print(z.query('k==6 and mask==False').round(3).to_string(index=False))
        write(z,HERE/f'strand_fits_{tag}.tsv',float_format='%.9g')


if __name__=='__main__':main()
