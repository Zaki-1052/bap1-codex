# investigations/nuclear/crossing.py
"""Test whether the genotype effect on the timing contrast varies with independent P14 intensity."""
from timing_strength import *
from sklearn.linear_model import LogisticRegression
from scipy.stats import rankdata, spearmanr

def overlap(d,ok,high,kind):
    w=np.zeros(len(d),float)
    s=d.loc[ok]
    p=public_scores(s,.05)
    keys=['ctrl4','ctrl14']
    if kind=='development_Brd4':keys+=['P22_Brd4']
    if kind=='ac_status':keys+=['P22_Brd4']
    terms=[]
    for k in keys:
        v=p[k].to_numpy(float)
        terms.extend([v,v**2,v**3])
        for q in [.1,.25,.5,.75,.9]:terms.append((v>np.quantile(v,q)).astype(float))
    if kind=='ac_status':
        terms.extend(pd.get_dummies(s.ac_frank,dtype=float).values.T)
    for i,j in combinations(keys,2):
        terms.extend([(p[i]*p[j]).values,(p[i]**2*p[j]).values,(p[i]*p[j]**2).values])
    t=np.column_stack(terms)
    t=t[:,t.std(0)>1.e-8]
    t=(t-t.mean(axis=0))/t.std(axis=0)
    y=high[ok]
    model=LogisticRegression(alpha=.01,solver='newton-cholesky',max_iter=100,tol=1.e-9)
    model.fit(t,y)
    assert model.n_iter_.max()<model.max_iter
    a=model.predict_proba(t)[:,1]
    w[ok]=np.where(y,1-a,a)
    assert (w>=0).all() and np.isfinite(w).all()
    post=(w[ok]*y)@t/(w[ok]*y).sum()-(w[ok]*(~y))@t/(w[ok]*(~y)).sum()
    return w,float(abs(post).max())

def design(d,panel):
    # Original timing selection and the same timing tails after matching the signal at both endpoints.
    for mode in ['unweighted','development','development_Brd4']+(['ac_status'] if panel=='frank' else []):
        for levels in ['tails','halves']:
            masks={}
            for side in [1,-1]:
                ok=d.time_group.eq(side).to_numpy()
                cutoff=3 if levels=='tails' else 5
                high=d.mid_bin.ge(10-cutoff).to_numpy()
                low=d.mid_bin.lt(cutoff).to_numpy()
                ok&=low|high
                if mode=='unweighted':w=ok.astype(float);imb=np.nan
                else:w,imb=overlap(d,ok,high,mode)
                for k,ix in [('strong',high),('weak',low)]:
                    g=w*ix
                    masks[(k,side)]=(g/g.sum(),int((ok&ix).sum()),imb)
            yield mode,levels,masks
    # No P14 inclusion filter. Independent of Bap1. Within normal P10×P20 bins ask whether
    # a high vs low intermediate signal retains information. Include only a clear endpoint contrast.
    ok=((d.d4+d.d14)/2>=.15)
    for label,selection in [('quantile',ok),('all_distal',np.ones(len(d),bool))]:
        y=d.loc[selection].copy()
        cuts=y.timing.quantile([.2,.8]).to_numpy()
        masks={}
        for side in [1,-1]:
            pred=(d.timing>=cuts[1] if side==1 else d.timing<=cuts[0])&selection
            q=d.loc[pred]
            # Split ties by their average rank. Bin endpoints, not output tracks.
            bins=pd.DataFrame({'a':pd.qcut(q.d4,10,labels=False,duplicates='drop'),
                               'b':pd.qcut(q.d14,10,labels=False,duplicates='drop'),'signal':q.d8})
            ranks=bins.groupby(['a','b']).signal.rank(pct=True)
            enough=bins.groupby(['a','b']).signal.transform('count')>=20
            high=np.zeros(len(d),bool)
            low=high.copy()
            high[q.index]=enough&(ranks>.7)
            low[q.index]=enough&(ranks<=.3)
            w,imb=overlap(d,high|low,high,'development')
            for k,ix in [('strong',high),('weak',low)]:
                u=w*ix
                masks[(k,side)]=(u/u.sum(),ix.sum(),imb)
        yield 'matched_mid',label,masks

def measures(panel,d,signal,dna,t):
    extra=public_scores(d,.05).rename(columns={'strength':'log_endpoint_mean'})
    extra['nref']=d.nref
    extra['ncg']=d.ncg
    extra['overlap_etv']=d.etv_bound.astype(float)
    extra['overlap_enh']=d.inside_enh.astype(float)
    if 'ac_frank' in d:extra=pd.concat([extra,pd.get_dummies(d.ac_frank,dtype=float,prefix='frank')],axis=1)
    signallog=np.log2(signal+.25)
    ranks=np.column_stack([rankdata(v)*100/len(d) for v in signal.T])
    effect=[];lib=[];support=[];record=[]
    for spec,level,weights in design(d,panel):
        base=dict(panel=panel,adjustment=spec,strength=level)
        y={}
        valid=True
        for (label,side),(w,n,z) in weights.items():
            assert np.isclose(w.sum(),1) and np.min(w)>=0
            number=1/(w@w)
            eligible=number>=100 and number/n>=.05 and (np.isnan(z) or z<.01)
            valid&=eligible
            data=dict(**base,activity=label,direction=side,n=n,ess=number,max_weight=w.max(),imbalance=z,supported=eligible)
            support.append(dict(**data,**dict(zip(extra.columns,w@extra.to_numpy(float)))))
            if eligible:
                sig=w@signal
                assert np.all(sig>0)
                y[(label,side)]={'ratio':np.log2(sig),'log':w@signallog,'rank':w@ranks,'dna':np.einsum('i,ijk->kj',w,dna)}
                if panel=='lineage' and (level in ['tails','quantile']):
                    i=np.flatnonzero(w>0)
                    record.append(pd.DataFrame(dict(source_index=d.source_index.iloc[i],weight=w[i])).assign(**data))
        if not valid:
            print('poor support',base,flush=True)
            continue
        # Signed sums of within-library quantities. First dimension is activity; second, timing.
        p1,p0,q1,q0=('strong',1),('strong',-1),('weak',1),('weak',-1)
        comparisons={'strong':[p1,p0],'weak':[q1,q0],'strong_minus_weak':[p1,p0,q0,q1],
                  'late_strength':[p1,q1],'early_strength':[p0,q0]}
        for name,keys in comparisons.items():
            for method in ['ratio','log','rank','dna']:
                value=sum((-1)**j*y[k][method] for j,k in enumerate(keys))
                head=dict(**base,contrast=name,method=method)
                if method=='dna':
                    for i,m in enumerate(CT):
                        for age,obs in dna_effect(value[i]):
                            add={}
                            if age=='adult':
                                x=value[i,12:]-value[i,8:12]
                                add=dict(b1=x[::2].mean(),b2=x[1::2].mean())
                            effect.append(dict(**head,mark=m,age=age,**obs,**add))
                        lib.append(META[['sample_id','stage','batch','condition']].rename(columns={'sample_id':'track'}).assign(
                           **head,mark=m,value=value[i]))
                else:
                    for m,age,obs in assays(value,t):
                        effect.append(dict(**head,mark=m,age=age,**obs))
                    lib.append(t[['track','mark','stage','batch','condition']].assign(**head,value=value))
    if record:pd.concat(record,ignore_index=True).to_parquet(TAB/f'{panel}_curve_weights.parquet',index=False,compression='zstd')
    return pd.DataFrame(effect),pd.DataFrame(support),pd.concat(lib,ignore_index=True)

def main():
    outputs=[]
    for panel in DATASETS:
        d,s,y=fixed(panel)
        # Apply genotype, age and replicate contrasts per library. No locus-based sample size.
        outputs.append(measures(panel,d,s,y,ORDER))
        z=outputs[-1][0]
        print(panel,flush=True)
        print(z.query("contrast=='strong_minus_weak' and mark in ['ac','atac','ub','z','core_sum','focal_hmc'] and age=='adult' and method in ['ratio','dna']").pivot(index=['adjustment','strength'],columns='mark',values='delta').round(3).to_string(),flush=True)
    for k,sets in zip(['effects','support','libraries'],zip(*outputs)):
        write(pd.concat(sets,ignore_index=True),TAB/f'midpoint_{k}.tsv.gz')
if __name__=='__main__':main()

