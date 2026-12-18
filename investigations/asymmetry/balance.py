# investigations/asymmetry/balance.py
"""Conditional within-site asymmetry with disjoint control libraries for the starting state."""
from direction import *
from sklearn.linear_model import LogisticRegression
from itertools import product

SELECTORS=['atac','ac','ub','z']
ANCHORS=MAIN+['z','zub','zac','me3','k36me2','k36me3','ring']

def diff_mean(d,name):
    x=d[name].to_numpy(float)
    y=d[name+'mean'].to_numpy(float)
    return np.column_stack((y-x/2,y+x/2))

def build(d,chrom_baseline,dna_baseline,other_changes):
    seq={k:d[[k+'_L',k+'_R']].to_numpy(float) for k in ['gc','nref','ncg']}
    seq['frac']=seq['ncg']/seq['nref']
    for k in ['nref','ncg']:seq[k]=np.log2(seq[k])
    seq.update({f'P12_{k}':diff_mean(d,'e_'+k+'_ctrl') for k in ['sum','hmc','ac','ub','me3']})
    hist={k:diff_mean(d,k+'_'+chrom_baseline+'ctrl') for k in ANCHORS}
    if dna_baseline:
        hist.update({k:diff_mean(d,k+'_'+dna_baseline+'ctrl') for k in ['sum','hmc']})
    data={**seq,**hist}
    features={}
    for name,x in data.items():
        assert x.shape==(len(d),2) and np.isfinite(x).all()
        if np.std(x)<1.e-8:continue
        # Calculate features on each side first, then take the signed R-L difference.
        z=(x-x.mean())/x.std()
        features[name]=x[:,1]-x[:,0]
        features[name+'^2']=z[:,1]**2-z[:,0]**2
        if name in ['sum','hmc','P12_sum','P12_hmc','ac','atac','z','ub','me3','nref','gc']:
            for p in [.1,.25,.50,.75,.9]:
                hi=(x>np.quantile(x,p)).astype(float)
                features[f'{name}_q{p:g}']=hi[:,1]-hi[:,0]
    for p,q in [('sum','hmc'),('gc','nref'),('sum','gc'),('P12_sum','P12_hmc'),
                ('ac','atac'),('z','ac'),('ub','ac'),('ub','atac'),('ac','sum'),
                ('atac','sum'),('ub','sum'),('z','sum'),('ub','k36me2'),('ub','me3')]:
        if p in data and q in data:
            u=(data[p]-data[p].mean())*(data[q]-data[q].mean())
            features[p+'*'+q]=u[:,1]-u[:,0]
    for k in other_changes:
        features['delta_'+k]=d[k].to_numpy(float)
        features['delta2_'+k]=features['delta_'+k]*d[k+'_broad'].to_numpy(float)
    x=pd.DataFrame(features)
    return x.loc[:,x.std()>1.e-7]

def weight(score,orient,x):
    # Each pair forms a conditional logistic term. The score equations balance weighted
    # arm means. The intercept balances how often the chosen side is right vs left.
    y=score>0
    assert np.array_equal(2*y.astype(int)-1,orient)
    signal=x.to_numpy(float)
    signal=signal/signal.std(axis=0)
    m=LogisticRegression(alpha=.005,fit_intercept=True,solver='newton-cholesky',
                         max_iter=100,tol=1.e-9,random_state=1)
    m.fit(signal,y)
    assert m.n_iter_.max()<100
    p=m.predict_proba(signal)[:,1]
    w=np.where(y,1-p,p)
    w/=w.sum()
    before=orient@signal/len(x)
    after=(orient*w)@signal
    assert np.isfinite(w).all() and np.min(w)>=0 and np.isclose(w.sum(),1)
    b=pd.DataFrame(dict(feature=x.columns,unweighted=before,weighted=after))
    return w,b

def empirical(d,score,orient,w,dna_test):
    assert np.isclose(w.sum(),1)
    c=d.chrom.map(RINDEX).to_numpy(int)
    den=RESAMPLE@np.bincount(c,weights=w,minlength=19)
    assert np.min(den)>0
    sw=orient*w
    targets=MOD if dna_test is None else [k+'_'+dna_test for k in MOD]
    y=d[targets].to_numpy(float)
    vals=sw@y
    assert np.isclose(vals[:2].sum(),vals[2],atol=1.e-5)
    weights=np.array([np.bincount(c,weights=sw*outcome,minlength=19) for outcome in y.T]).T
    boots=(RESAMPLE@weights)/den[:,None]
    lo,hi=np.quantile(boots,[.025,.975],axis=0)
    chromatin={k:float(sw@d[k].to_numpy(float)) for k in ANCHORS}
    info=dict(N=len(d),ESS=1/(w@w),max_weight=w.max(),frac_right=w@(orient>0),
              score=w@np.abs(score),**chromatin)
    for i,k in enumerate(MOD):
        ysample=d[[f'{k}_y{v}' for v in range(8)]].to_numpy(float)
        strata=sw@(ysample[:,4:]-ysample[:,:4])
        keep=([0,1,2,3] if dna_test is None else ([0,2] if dna_test=='A' else [1,3]))
        assert np.isclose(strata[keep].mean(),vals[i],atol=2.e-6)
        row=dict(**info,outcome=k,effect=vals[i],chr025=lo[i],chr975=hi[i],
                 positive=w@((orient*y[:,i])>1.e-5),negative=w@((orient*y[:,i])< -1.e-5),
                 control=sw@ysample[:,keep].mean(axis=1),min_pair=strata[keep].min(),
                 max_pair=strata[keep].max(),early=sw@d['e_'+k].to_numpy(float))
        for j in keep:
            row[f'ctrl{j}']=sw@ysample[:,j]
            row[f'mut{j}']=sw@ysample[:,j+4]
        yield row

def sweep(d,b,k,split):
    comp={'A':'B','B':'A'}
    s=d[k+'_'+split].to_numpy(float)
    threshold=np.quantile(abs(s),.8)
    eligible=(abs(s)>=threshold)&(s!=0)
    sub=d[eligible]
    raw=s[eligible]
    orient=np.sign(raw)
    labels=dict(reference='lineage',band=b,selector=k,chip_split=split,threshold=threshold)
    design=[('baseline',None,[])]
    for control in ['A','B']:
        design.append(('baseline_DNA',control,[]))
        design.append(('other_marks',control,[j for j in ANCHORS if j!=k]))
    detail=[]
    diag=[]
    nonzero={}
    for model,control,extra in design:
        x=build(sub,comp[split],control,extra)
        w,bal=weight(raw,orient,x)
        meta=dict(**labels,model=model,dna_test=comp[control] if control else 'both')
        # At the longest scale some panels have near-perfect separation. Preserve the diagnostics
        # and withhold estimates when balance fails or few observations carry the comparison.
        ess=1/(w@w)
        quality=dict(imbalance=bal.weighted.abs().max(),intercept=abs(orient@w),ess_ratio=ess/len(w))
        supported=quality['intercept']<.0001 and quality['imbalance']<.005 and ess>=500 and quality['ess_ratio']>=.02
        diag.append(bal.assign(**meta,**quality,supported=supported))
        if supported:
            detail.extend([dict(**meta,**quality,supported=True,**a) for a in empirical(sub,raw,orient,w,comp[control] if control else None)])
        else:
            print('UNSUPPORTED, omitting effects',meta,quality,flush=True)
            detail.extend([dict(**meta,**quality,supported=False,N=len(w),ESS=ess,max_weight=w.max(),outcome=v) for v in MOD])
        nonzero[model+'_'+meta['dna_test']]=w
    weights=pd.DataFrame(dict(id=sub.id.values,orientation=orient.astype(int),**nonzero))
    return detail,pd.concat(diag,ignore_index=True),weights

def main():
    dgn=[];output=[]
    wd=DEST/'weights'
    wd.mkdir(exist_ok=True,parents=True)
    for b in range(len(BANDS)):
        d=load('lineage',b)
        for k,split in product(SELECTORS,['A','B']):
            detail,check,w=sweep(d,b,k,split)
            output.extend(detail);dgn.append(check)
            w.to_parquet(wd/f'{b}_{k}_{split}.parquet',index=False,compression='zstd')
            print(b,k,split,round(check.weighted.abs().max(),6),flush=True)
            print(pd.DataFrame(detail).pivot(index=['model','dna_test','ESS'],columns='outcome',values='effect').round(3).to_string(),flush=True)
    write(pd.DataFrame(output),TAB/'balanced.tsv')
    write(pd.concat(dgn,ignore_index=True),TAB/'balance_checks.tsv.gz')
    print('done',len(output))
if __name__=='__main__':main()

