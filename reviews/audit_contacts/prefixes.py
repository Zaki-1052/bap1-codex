# reviews/audit_contacts/prefixes.py
"""Compare archived randomization means with analytic expectations from the installed sampler."""
from overlap import *
def weighted_starts(lengths,multiplicity,w):
    # A length L contributes L-w+1 legal starts if L >= w.
    order=np.argsort(lengths)
    size=lengths[order]
    m=multiplicity[order]
    i=np.searchsorted(size,w)
    def tail(x):
        return np.r_[np.cumsum(x[::-1],dtype=np.int64)[::-1],0][i]
    return tail(size*m)-(w-1)*tail(m)

def prefix_probs(space,target,w):
    # Each endpoint E generates a separate [0,E) prefix of the corresponding chromosome.
    # Ignore the half-unit weight at the two extreme rounded runif endpoints.
    gaps=[]; counts=[]
    E=space.end.to_numpy(np.int64)
    starts=weighted_starts(E,np.ones_like(E),w)
    b=merged(target).sort_values(cols)
    for c,x in space.groupby('chrom'):
        ends=np.sort(x.end.to_numpy(np.int64))
        u=b[b.chrom.eq(c)]
        s=u.start.to_numpy(np.int64)
        e=np.r_[0,u.end.to_numpy(np.int64)]
        # Complete gaps and the segment after the last included target.
        gaps.extend([s-e[:-1],np.maximum(ends-e[np.searchsorted(s,ends,side='right')],0)])
        counts.extend([len(ends)-np.searchsorted(ends,s),np.ones_like(ends)])
    missed=weighted_starts(np.concatenate(gaps),np.concatenate(counts),w)
    assert (starts>=missed).all() and (starts>0).all()
    return 1-missed/starts

def prefix_test():
    p=pd.DataFrame([['chr1',3,7],['chr1',12,13],['chr1',15,24],['chr2',4,6]],columns=cols)
    t=pd.DataFrame([['chr1',0,1],['chr1',3,6],['chr1',7,10],['chr1',12,16],['chr1',18,19]],columns=cols)
    w=np.arange(1,24)
    expected=[]
    for k in w:
        intervals=pd.DataFrame([(c,s,s+k) for c,_,e in p.itertuples(index=False,name=None) for s in range(e-k+1)],columns=cols)
        expected.append(hit(intervals,t).mean())
    np.testing.assert_allclose(prefix_probs(p,t,w),expected)
    test_placements()

def clipped(a,space):
    d=bf.overlap(merged(a),space,how='inner',return_overlap=True)
    return merged(d.assign(start=d.overlap_start,end=d.overlap_end))

def study(mode,study):
    suf='_summit' if mode=='summit' else ''
    kind={'loops':'261101_HM_in_loops','crosswise':'261101_HM_crosswise',
          'K27ac':'261101_H2Aub_crossage','K27me3':'261101_H2Aub_crossage'}[study]
    dirs[kind]=runs/kind/'beds'
    tag=study+'_' if study.startswith('K') else ''
    files=list((runs/kind/('spatial_'+tag+mode)).glob('*combined.csv'))
    assert len(files)==1
    src=pd.read_csv(source(files[0]))
    targets=list(src.TargetSet.unique())
    nfield='n_query' if 'n_query' in src else 'n_query_clipped'
    if study in ('loops','crosswise'):
        pools={m:merged(load(kind,m+'_consensus')) for m in ['ATAC','K27ac','K27me3','K119ub']}
        if study=='loops':
            pools={'all':merged(pd.concat(list(pools.values()),ignore_index=True))}
        q={s:load(kind,s+suf) for s in src.QuerySet.unique()}
        t=q if study=='crosswise' else {s:load(kind,s) for s in targets}
    else:
        pools={'all':merged(load(kind,study+'_consensus'))}
        t=q={s:clipped(load(kind,s+suf),pools['all']) for s in targets}
    rows=[]
    for k,pool in pools.items():
        chosen=[s for s in q if k=='all' or s.startswith(k+'_')]
        use={s:within(q[s],pool) for s in chosen}
        for name,b in t.items():
            gaps=bf.subtract(pool,merged(b))
            for s in chosen:
                ref=src.loc[(src.QuerySet==s)&(src.TargetSet==name)].iloc[0]
                observed=hit(q[s],b)
                assert len(q[s])==ref[nfield] and observed.sum()==ref.observed,(study,mode,s,name,len(q[s]),ref[nfield],observed.sum(),ref.observed)
                w=(q[s].end-q[s].start).to_numpy()
                prefix=prefix_probs(pool,b,w).sum()
                cover=use[s]
                expected=(1-placements(gaps,w[cover])/placements(pool,w[cover])).sum()
                actual=observed[cover].sum()
                rows.append(dict(study=study,mode=mode,query=s,target=name,archived_n=len(w),archived_hits=ref.observed,archived_mean=ref.null_mean,
                                 archived_sd=ref.null_sd,archived_z=ref.z,prefix_mean=prefix,
                                 discrepancy_SE=(prefix-ref.null_mean)/max(.0005,ref.null_sd/100),
                                 supported_n=sum(cover),supported_hits=actual,legal_mean=expected,
                                 sign_change=np.sign(ref.z)!=np.sign(actual-expected)))
    df=pd.DataFrame(rows)
    print(study,mode,len(df),'max mean discrepancy in MC SE',df.discrepancy_SE.abs().max(),'median',df.discrepancy_SE.abs().median())
    return df

if __name__=='__main__':
    out=Path(sys.argv[1])
    out.mkdir(exist_ok=False)
    print(sys.version,pd.__version__,np.__version__,bf.__version__)
    prefix_test()
    for mode in ['fullpeak','summit']:
        for case in ['loops','crosswise','K27ac','K27me3']:
            result=study(mode,case)
            result.to_csv(out/(case+'_'+mode+'.tsv'),sep='\t',index=False)
    pd.DataFrame(manifest.items(),columns=['path','sha256']).to_csv(out/'inputs.tsv',sep='\t',index=False)
