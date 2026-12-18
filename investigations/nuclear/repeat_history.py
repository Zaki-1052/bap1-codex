# investigations/nuclear/repeat_history.py
"""Separate the two Frank replicates and measure residual normal history in the withheld samples."""
from temporal_split import *
from scipy.stats import t as student

TARGETS=['Frank','Zhao']


def chromosome_estimate(x,context,weights):
    s=weights.copy()
    use=x[['chrom','source_index']].merge(s,on=['chrom','source_index'],how='left',validate='one_to_one')
    a=use.w_high.fillna(0).to_numpy()
    b=use.w_low.fillna(0).to_numpy()
    assert np.allclose([a.sum(),b.sum()],[1,1])
    def residual(w):
        coef=x.chrom.map({c:i for i,c in enumerate(AUTO)}).to_numpy()
        n=np.bincount(coef,weights=w)
        v=np.column_stack([np.bincount(coef,weights=w*z) for z in context.T])
        return np.vstack([v.sum(axis=0),(v.sum(axis=0)-v)/(1-n[:,None])])
    return residual(a),residual(b)


def jackknife(x,p,d):
    w=pd.read_parquet(TAB/'history_weights.parquet')
    output=[]
    meta=ORDER[ORDER.mark.isin(RETAIN)]
    for (key,model),t in w.groupby(['target','model']):
        a,b=chromosome_estimate(x,p,t)
        q,r=chromosome_estimate(x,d.reshape(len(d),-1),t)
        y=np.log2(a[:,meta.index]/b[:,meta.index])
        z=(q-r).reshape(-1,16,len(CT))
        results={}
        for (age,mark),sub in meta.groupby(['stage','mark']).indices.items():
            if age not in ['P12','adult']:continue
            labels=meta.iloc[sub].condition.to_numpy()
            results[age,mark]=y[:,sub[labels=='mut']].mean(axis=1)-y[:,sub[labels=='ctrl']].mean(axis=1)
        for j,mark in enumerate(CT):
            for age,i in [('adult',8),('P12',0)]:
                results[age,mark]=z[:,i+4:i+8,j].mean(axis=1)-z[:,i:i+4,j].mean(axis=1)
        for stage,mark in list(results):
            if stage=='adult' and ('P12',mark) in results:
                results['adult_minus_P12',mark]=results[stage,mark]-results['P12',mark]
        for (stage,mark),val in results.items():
            g=val[1:]
            half=student.ppf(.975,18)*np.sqrt(18./19*((g-g.mean())**2).sum())
            output.append(dict(target=key,model=model,stage=stage,mark=mark,value=val[0],lo=val[0]-half,
                         hi=val[0]+half,drop_min=g.min(),drop_max=g.max()))
    y=pd.DataFrame(output)
    check=read(TAB/'history_matched.tsv.gz').query("method!='average_log'")
    joined=y.merge(check,on=['target','model','stage','mark'],validate='one_to_one')
    assert len(y)==len(joined)
    np.testing.assert_allclose(joined.value,joined.delta,atol=5.e-8)
    write(y,TAB/'history_chromosomes.tsv.gz',float_format='%.10g')
    print('verified effect rows',len(joined),flush=True)


def swap(x,p,d):
    out=[];markers=[];keep=[]
    for f7,f60 in product([1,2],repeat=2):
        z=x.copy()
        z['Frank']=np.log2((z[f'P60_{f60}']+.1)/(z[f'P7_{f7}']+.1))
        z['raw7']=np.log2(z[f'P7_{f7}']+.1)
        z['raw60']=np.log2(z[f'P60_{f60}']+.1)
        z['Frank_strength']=(z.raw7+z.raw60)/2
        z['held_Frank']=np.log2((z[f'P60_{3-f60}']+.1)/(z[f'P7_{3-f7}']+.1))
        for target,given in [('Frank','Zhao'),('Zhao','Frank')]:
            order=z[given].groupby(z.mid_bin).rank(pct=True)
            bins=z.mid_bin*10+np.minimum(9,(order*10).astype(int))
            selected=tails(z[target],bins)
            mask=selected!=0
            high=selected[mask]==1
            sub=z[mask]
            for model in ['raw','all_measured']:
                if model=='raw':
                    a,b=high/high.sum(),(~high)/(~high).sum()
                else:
                    a,b,err=overlap(sub[options(target)[model]],high)
                info=dict(rank_P7=f7,rank_P60=f60,target=target,model=model,high=high.sum(),low=(~high).sum(),
                          ess_high=1/(a@a),ess_low=1/(b@b))
                for m in ['Frank','Zhao','held_Frank','P63_mature','P14_mature','P07_mature']:
                    y=sub[m].to_numpy()
                    markers.append(dict(**info,mark=m,diff=(a-b)@y,high_avg=a@y,low_avg=b@y))
                data=measure_weighted(a,b,p,d,np.flatnonzero(mask))
                for row in test_scores(data):
                    if row['mark'] in ['ac','ub','atac','core_sum','focal_hmc']:out.append({**info,**row})
                keep.append(sub[['source_index']].assign(rank_P7=f7,rank_P60=f60,target=target,model=model,
                                                          weight_high=a,weight_low=b))
    u=pd.DataFrame(out)
    v=pd.DataFrame(markers)
    write(u,TAB/'history_repeated.tsv.gz',float_format='%.10g')
    write(v,TAB/'history_repeated_balance.tsv',float_format='%.10g')
    pd.concat(keep).to_parquet(TAB/'history_repeated_weights.parquet',compression='zstd',index=False)
    print(v[v.mark.isin(['Frank','Zhao','held_Frank'])].groupby(['target','model','mark'])['diff'].agg(['mean','min','max']).round(4))
    print(u.query("stage=='adult' and method!='average_log'").groupby(['target','model','mark']).delta.agg(['mean','min','max']).round(4))


if __name__=='__main__':
    x,p,d=load_inputs()
    jackknife(x,p,d)
    swap(x,p,d)
