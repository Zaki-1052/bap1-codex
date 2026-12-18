# investigations/nuclear/timing_strength.py
"""Compare a ratio of total signals and typical-site effects for two normal reference definitions."""
from trajectory import *
from scipy.stats import rankdata

def fixed(panel):
    d,signal,dna=load(panel)
    ext=public_scores(d,.05)
    p=TAB/f'{panel}_timing_groups.parquet'
    pick=pd.read_parquet(p,filters=[('score','=','timing'),('stratified_by','=','ctrl8')])
    assert not pick.source_index.duplicated().any()
    out=d[['chrom','center','source_index']].merge(pick,on=['source_index','chrom','center'],how='left',validate='one_to_one')
    assert out.source_index.equals(d.source_index)
    assert out.group.notna().equals(d.d8.ge(.15))
    d['time_group']=out.group
    d['mid_bin']=out.stratum
    d['timing']=ext.timing
    return d,signal,dna

def overlap_weight(v,s,ok,nbin):
    """Each common stratum contributes according to the harmonic mean of support."""
    frame=pd.DataFrame(dict(value=v,positive=s))
    strat=frame.loc[ok,'value']
    if pd.api.types.is_numeric_dtype(strat):strat=pd.qcut(strat,nbin,labels=False,duplicates='drop')
    frame['stratum']=strat
    c=pd.crosstab(frame.stratum,frame.positive)
    assert {True,False}<=set(c.columns)
    p=c[True]/c.sum(axis=1)
    prob=frame.stratum.map(p).to_numpy(float)
    a=np.where(ok&s,1-prob,0.)
    b=np.where(ok&~s,prob,0.)
    assert np.isclose(a.sum(),b.sum()) and a.sum()>0 and np.isfinite(a+b).all()
    return a/a.sum(),b/b.sum()

def binary(hi,lo):
    assert not np.any(hi&lo)
    assert min(hi.sum(),lo.sum())>10
    return np.asarray(hi/hi.sum()),np.asarray(lo/lo.sum())

def weights(d,panel):
    t=d.time_group
    high=t.eq(1).to_numpy()
    low=t.eq(-1).to_numpy()
    yield 'timing_all',binary(high,low)
    for i in range(10):
        m=d.mid_bin.eq(i).to_numpy()
        yield f'bin{i+1}',binary(high&m,low&m)
    for level,ids in [('weak',[0,1,2]),('medium',[3,4,5,6]),('strong',[7,8,9])]:
        m=d.mid_bin.isin(ids).to_numpy()
        yield level,binary(high&m,low&m)
    if panel=='frank':
        v=d.ac_frank.eq('Late').to_numpy()
        u=d.ac_frank.eq('Early').to_numpy()
        yield 'broad_all',binary(v,u)
        yield 'broad_match_d8',overlap_weight(d.d8,v,v|u,30)
        yield 'broad_match_timing',overlap_weight(d.timing,v,v|u,30)
        yield 'broad_active',binary(v&(d.d8>=.15),u&(d.d8>=.15))
        yield 'broad_active_match_d8',overlap_weight(d.d8,v,(v|u)&(d.d8>=.15),30)
        yield 'broad_d8_low',binary(v&(d.d8<.15),u&(d.d8<.15))
        yield 'timing_match_broad_class',overlap_weight(d.ac_frank,high,high|low,1)
        for label in ['Both','Early','Late','Neither','Uncertain']:
            flag=d.ac_frank.eq(label).to_numpy()
            if min((high&flag).sum(),(low&flag).sum())>10:yield 'timing_within_'+label,binary(high&flag,low&flag)

def summary(panel):
    d,signal,dna=fixed(panel)
    t=ORDER
    log=np.log2(signal+.25)
    ranks=np.column_stack([rankdata(x)*100/len(d) for x in signal.T])
    large=[];assay=[]
    for label,(a,b) in weights(d,panel):
        a=np.asarray(a);b=np.asarray(b)
        assert a.shape==(len(d),) and np.max(a*b)==0
        info=dict(panel=panel,subset=label,n1=(a>0).sum(),n0=(b>0).sum(),ess1=1/(a@a),ess0=1/(b@b),
                  mean_d8_1=a@d.d8.values,mean_d8_0=b@d.d8.values,mean_d4_1=a@d.d4.values,mean_d4_0=b@d.d4.values,
                  mean_d14_1=a@d.d14.values,mean_d14_0=b@d.d14.values,history=(a-b)@d.timing.values)
        observed=a@signal
        early=b@signal
        assert np.all(observed>0) and np.all(early>0)
        log_ratio=np.log2(observed/early)
        geo=(a-b)@log
        for key,y in [('ratio',log_ratio),('log',geo),('rank', (a-b)@ranks)]:
            for mark,age,p in assays(y,t):
                assay.append(dict(**info,method=key,mark=mark,age=age,**p))
        for k,m in enumerate(CT):
            y=(a-b)@dna[:,:,k]
            for age,p in dna_effect(y):
                assay.append(dict(**info,method='mean',mark=m,age=age,**p))
        for age in ['P12','adult']:
            sub=t[t.mark.eq('ac')&t.stage.eq(age)]
            for i in sub.index:
                high=signal[:,i]*a;low=signal[:,i]*b
                large.append(dict(**info,mark='ac',age=age,track=t.track[i],condition=t.condition[i],
                        log_ratio=log_ratio[i],geo=geo[i],high=observed[i],low=early[i],
                        top10_high=np.sort(high)[-int(np.ceil(.10*(a>0).sum())):].sum()/high.sum(),
                        top10_low=np.sort(low)[-int(np.ceil(.10*(b>0).sum())):].sum()/low.sum()))
    table=pd.DataFrame(assay)
    print(panel,flush=True)
    print(table.query("mark=='ac'").pivot(index=['subset','n1','n0'],columns=['method','age'],values='delta').round(3).to_string())
    return table,pd.DataFrame(large)

def main():
    x,y=zip(*(summary(panel) for panel in DATASETS))
    write(pd.concat(x,ignore_index=True),TAB/'strength_effects.tsv.gz')
    write(pd.concat(y,ignore_index=True),TAB/'strength_libraries.tsv.gz')
if __name__=='__main__':main()

