# investigations/fragments/history_counts.py
"""Measure effects of the already defined normal histone rankings with new raw fragments."""
from contrasts import *
from itertools import product

NORMAL=R/'investigations/nuclear/results'
SUPPORT=['Frank','Zhao','Laas']
TAGS=['H3K27acEarly','H3K27acLate','ATAC']


def weights(panel):
    """Use exactly the same loci for the realignment and preprocessed tracks."""
    x=pd.read_parquet(NORMAL/f'normal_{panel}_groups.parquet',use_threads=False)
    ref=read(NORMAL/f'normal_{panel}_scores.tsv.gz')
    fields=['chrom','center','source_index']
    assert ref.source_index.is_unique
    for (target,rule),g in x.groupby(['reference','rule']):
        if target not in SUPPORT+['original'] or rule not in ['quintiles','detection']:continue
        assert np.array_equal(g[fields].values,ref[fields].values)
        a=g.value.gt(0).to_numpy()
        b=g.value.lt(0).to_numpy()
        assert min(a.sum(),b.sum())>0
        yield ref[fields].assign(a=a/a.sum(),b=b/b.sum()),target,rule,-1,-1
    if panel!='lineage':return
    h=pd.read_parquet(NORMAL/'history_weights.parquet',use_threads=False)
    for (target,model),y in h.groupby(['target','model']):
        if model not in ['raw','all_measured','third_chromatin']:continue
        yield y[fields].assign(a=y.w_high,b=y.w_low),target,'conditional_'+model,-1,-1
    s=pd.read_parquet(NORMAL/'temporal_split_weights.parquet',use_threads=False)
    for (target,model,c,h),y in s.groupby(['target','model','c','h']):
        if model!='study_both':continue
        yield y[fields].assign(a=y.high,b=y.low),target,model,c,h


def samples(tag):
    meta=read(DATA/f'{tag}_libraries.tsv')
    assert meta.public_name.is_unique
    t=read(DATA/f'{tag}_track_match.tsv')
    expected=read(NORMAL/'temporal_split_samples.tsv',dtype={'nominal_date':str}).set_index('track')
    match=[]
    for r in meta.itertuples():
        u=t[t['sample'].eq(r.public_name)]
        ranks={}
        for method in ['proper','unique']:
            g=u[u.method.eq(method)]
            assert len(g)==len(meta)
            for stat in ['pearson','residual']:
                v=g.sort_values(stat,ascending=False)
                best=v.iloc[0]
                ranks[method+'_'+stat]=best.track
                ranks[method+'_'+stat+'_r']=best[stat]
                ranks[method+'_'+stat+'_gap']=best[stat]-v.iloc[1][stat]
        track=ranks['proper_pearson']
        spec=expected.loc[track]
        assert spec.condition==r.gt and spec.stage==r.stage and spec.mark==('atac' if tag=='ATAC' else 'ac')
        exp_date=r.collection_date
        if r.stage=='P12':exp_date=exp_date.replace('-','')[2:]
        match.append(dict(sample=r.public_name,track=track,date=r.collection_date,nominal=spec.nominal_date,
                          same_date=exp_date==spec.nominal_date,arm=int(spec.arm),**ranks))
    z=pd.DataFrame(match)
    print(z[['sample','track','date','nominal','proper_pearson_r','proper_pearson_gap','proper_residual']].round(4).to_string(index=False))
    write(z,DATA/(tag+'_mapping.tsv'))
    assert z.track.nunique()==len(z) and z.same_date.all(), 'Check date split against measured identity before testing'
    return meta.merge(z[['sample','track','arm']],on='sample',validate='one_to_one')


def panel_matrices(meta,panel):
    v=[]
    for row in meta.itertuples():
        f=DIR/(row.public_name+'.parquet')
        assert hash_file(f)==row.digest
        t=pd.read_parquet(f,filters=[('source','=',panel)],use_threads=False)
        assert np.array_equal(t.i,np.arange(len(t)))
        if not v:loc=t[['chrom','center','i']]
        else:assert t[['chrom','center','i']].equals(loc)
        v.append(t[[f'{s}_{w}' for s,w in product(FILTERS,HALF)]].to_numpy())
    return loc,np.stack(v,axis=2).astype('f8')


def measure_all():
    meta=pd.concat([samples(k) for k in TAGS],ignore_index=True)
    rows=[]
    for panel in ['frank','lineage']:
        loc,all_counts=panel_matrices(meta,panel)
        specs=list(product(FILTERS,HALF))
        for frame,target,model,c,h in weights(panel):
            idx=frame.source_index.to_numpy()
            np.testing.assert_array_equal(frame[['chrom','center']].values,loc.iloc[idx][['chrom','center']].values)
            w=frame[['a','b']].to_numpy().T
            np.testing.assert_allclose(w.sum(axis=1),1)
            assert np.all(w>=0) and np.max(w[0]*w[1])==0
            take=np.ones(len(meta),dtype=bool) if c<0 else meta.arm.ne(c).to_numpy()
            s=meta.loc[take,['sample','stage','collection_date','sex','gt','assay','track','arm']].copy()
            val=all_counts[idx][:,:,take]
            grouped=(w@val.reshape(len(w.T),-1)).reshape(2,len(specs),len(s))
            assert np.all(grouped>0)
            for j,(method,width) in enumerate(specs):
                a,b=grouped[:,j]
                rows.append(s.assign(panel=panel,reference=target,model=model,chrom_split=c,dna_split=h,
                                     method=method,width=width,high=a,low=b,value=np.log2(a/b)))
    return pd.concat(rows,ignore_index=True)


def summarize(x):
    keys=['panel','model','chrom_split','dna_split','method','width']
    diff=x[x.reference.isin(['Frank','Zhao'])].copy()
    values=diff.pivot(index=keys+['sample'],columns='reference',values='value')
    assert values.notna().all().all()
    z=diff[diff.reference.eq('Frank')].copy().set_index(keys+['sample'])
    z['value']=values.Frank-values.Zhao
    z['reference']='Frank_minus_Zhao'
    z['high']=z['low']=np.nan
    scores=pd.concat([x,z.reset_index()],ignore_index=True)
    out=[]
    for k,g in scores.groupby([*keys,'reference']):
        head=dict(zip([*keys,'reference'],k))
        fits={}
        for assay,v in g.groupby('assay'):
            assert v['sample'].is_unique
            fits[assay]=test(v.value,v['gt'].eq('mut'),v.collection_date)
            out.append(dict(**head,assay=assay,**fits[assay]))
        assert set(fits)==set(TAGS)
        out.append(dict(**head,assay='interaction',**compare(fits,*TAGS[:2])))
    result=pd.DataFrame(out)
    write(result,DATA/'history_frag.tsv.gz',float_format='%.10g')
    show=result[(result.method=='unique')&(result.width==500)&(result.chrom_split==-1)]
    print(show.pivot(index=['panel','model','reference'],columns='assay',values='delta').round(4).to_string())


if __name__=='__main__':
    ratios=measure_all()
    write(ratios,DATA/'history_frag_libraries.tsv.gz',float_format='%.10g')
    summarize(ratios)
