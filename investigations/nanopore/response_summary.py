# investigations/nanopore/response_summary.py
"""Evaluate association and chromosome-held-out prediction from within-tile sums of products."""
import argparse
from data import np,pd,TAB,AUTO,read,write
from phenotype import (ALL,SEQ,STATES,QUAD,SQUARE,QUALITY,POLARITY,NEGATIVE,OUTCOME,ENDPOINT,
                       FAMILIES,SETS,SPECS,SPLITS)
from summarize import interval

YLAB=[f'{k}_{e}' for k in FAMILIES for e in ENDPOINT]
SUFFIXES=['F','M']
MAIN=POLARITY[:2]


def load(prefix):
    index=read(TAB/(prefix+'_index.tsv'),dtype={'split':str})
    with np.load(TAB/(prefix+'_moments.npz')) as f:
        fields=f['fields'].tolist()
        assert fields==(ALL if prefix=='phenotype' else ALL[len(SEQ):])
        values=f['values']
    n=len(fields)
    assert values.shape==(len(index),n*(n+1)//2)
    covariance=np.zeros((len(index),n,n))
    a,b=np.triu_indices(n)
    covariance[:,a,b]=values
    covariance[:,b,a]=values
    return index,covariance,fields


def baseline(spec,which):
    seq=[] if spec=='exact' else [k for k in SEQ if not (spec=='strict' and k=='extra_cg')]
    screen=STATES[:4]+[q for q,(_,j) in zip(QUAD,SQUARE) if j<4]
    models={'none':[],'sequence':seq,'screen':seq+screen,'chemistry':seq+STATES+QUAD,
            'quality':seq+STATES+QUAD+QUALITY,'opposite':seq+screen+QUALITY,
            'include_H':seq+STATES+QUAD+QUALITY+['TET_H']}
    return models[which]


def select(cov,fields,terms):
    ix=[fields.index(k) for k in terms]
    return cov[...,ix,:][...,:,ix]


def solve(xx,xy):
    # Check the condition number after diagonal scaling, then return coefficients in the original units.
    sd=np.sqrt(np.diagonal(xx,axis1=-2,axis2=-1))
    assert np.isfinite(sd).all() and sd.min()>0
    norm=xx/(sd[...,None]*sd[...,None,:])
    cond=np.linalg.cond(norm)
    assert np.isfinite(cond).all() and np.max(cond)<1.e6,np.max(cond)
    beta=np.linalg.solve(norm,xy/sd[...,None])/sd[...,None]
    return beta,np.max(cond)


def fit(cov,fields,controls,exposure):
    selected=select(cov,fields,controls+exposure+OUTCOME)
    p=len(controls)+len(exposure)
    beta,condition=solve(selected[...,:p,:p],selected[...,:p,p:])
    b=beta[...,len(controls):,:].reshape(*cov.shape[:-2],len(exposure),len(YLAB),2)
    return b,condition


def reliability(cov,fields,controls):
    columns=[a+s for s in ['2','3'] for a in MAIN]
    z=select(cov,fields,controls+columns)
    p=len(controls)
    r=z[...,p:,p:]
    if controls:
        beta,_=solve(z[...,:p,:p],z[...,:p,p:])
        r=r-z[...,p:,:p]@beta
    sd=np.sqrt(np.diagonal(r,axis1=-2,axis2=-1))
    corr=r/(sd[...,None]*sd[...,None,:])
    assert np.nanmax(np.abs(corr))<=1.+1.e-8
    return np.stack([corr[...,0,2],corr[...,1,3]],axis=-1)


def predict(cov,fields,controls,exposure):
    """Five-fold chromosome split, recomputed with each chromosome deleted.

    The measured target is the deviation from the observed tile mean in the held-out
    female and male pools averaged together. The test-tile mean is not a predictor.
    """
    want=controls+exposure+OUTCOME
    z=select(cov,fields,want)
    p=len(controls)+len(exposure)
    assert z.shape[:2]==(4,19) and len(controls)>0
    # Collapse paired female and male targets by the same linear transformation of both Gram axes.
    transform=np.zeros((len(want),p+len(YLAB)))
    transform[:p,:p]=np.eye(p)
    transform[p:,p:]=np.repeat(np.eye(len(YLAB))*.5,2,axis=0)
    paired=transform.T@z@transform
    folds=np.arange(19)%5
    sums=np.stack([paired[:,folds==k].sum(1) for k in range(5)],axis=1)
    total=sums.sum(1,keepdims=True)
    yy=np.diagonal(total[...,p:,p:],axis1=-2,axis2=-1)
    err_orig=np.concatenate([yy,yy-np.diagonal(paired[...,p:,p:],axis1=-2,axis2=-1)],axis=1)
    assert err_orig.min()>0
    errors=[np.zeros_like(err_orig),np.zeros_like(err_orig)]
    for k in range(5):
        train0=total-sums[:,k:k+1]
        test0=sums[:,k:k+1]
        omit_test=(folds==k)[None,:,None,None]*paired
        train=np.concatenate([train0,train0-(paired-omit_test)],axis=1)
        test=np.concatenate([test0,test0-omit_test],axis=1)
        for j,width in enumerate([len(controls),p]):
            beta,_=solve(train[...,:width,:width],train[...,:width,p:])
            b=test[...,:width,:width]@beta-2*test[...,:width,p:]
            sse=np.diagonal(test[...,p:,p:],axis1=-2,axis2=-1)+np.sum(beta*b,axis=-2)
            assert np.min(sse)>0
            errors[j]+=sse
    baseline_sse,full_sse=errors
    return np.stack([100.*(1.-baseline_sse/err_orig),100.*(1.-full_sse/err_orig),
                     100.*(baseline_sse-full_sse)/err_orig],axis=-1)


def compact(values,exact):
    ans=dict(value=values[:,0].mean(0),split_min=values[:,0].min(0),split_max=values[:,0].max(0))
    if not exact:
        ans.update(interval(values))
    return ans


def flatten(records,arr,axes,names,meta,exact):
    index=pd.MultiIndex.from_product(axes,names=names)
    vals=compact(arr,exact)
    d=pd.DataFrame({k:v.ravel() for k,v in vals.items()},index=index)
    records.append(d.reset_index().assign(**meta))


def summarize(prefix):
    exact=prefix=='exact_words'
    index,mat,fields=load(prefix)
    slopes=[]
    poolrows=[]
    reliability_rows=[]
    scores=[]
    condition=[]
    gap=[]
    by={}
    for spec in (['exact'] if exact else SPECS):
        for group in SETS:
            if exact:
                sub=index[index.group==group]
                ids=sub.index.to_numpy()
                assert sub.split.tolist()==SPLITS
                sizes=sub[['dyads','tiles']].values
                m=mat[ids,None]
            else:
                sub=index[(index.group==group)&(index.version==spec)]
                ids=sub.index.to_numpy()
                ref=pd.MultiIndex.from_product([SPLITS,AUTO])
                order=sub.set_index(['split','chrom']).index.get_indexer(ref)
                assert np.min(order)>=0,(spec,group)
                per=mat[ids[order]].reshape(4,19,len(fields),len(fields))
                sizes=sub[['dyads','tiles']].values[order].reshape(4,19,2).sum(axis=1)
                full=per.sum(axis=1,keepdims=True)
                m=np.concatenate([full,full-per],axis=1)
            meta=dict(version=spec,group=group,dyads_min=sizes[:,0].min(),dyads_max=sizes[:,0].max(),
                      tiles_min=sizes[:,1].min(),tiles_max=sizes[:,1].max())
            models=['quality'] if exact or spec=='strict' else ['none','sequence','screen','chemistry','quality','include_H']
            for model in models:
                controls=baseline(spec,model)
                attr=dict(**meta,model=model)
                r=reliability(m,fields,controls)
                flatten(reliability_rows,r,[MAIN],['variable'],attr,exact)
                samples={'mean':(MAIN,controls)}
                if model=='quality' and not exact:
                    samples.update(dict(shift=(NEGATIVE,controls)))
                    for suffix,other in [('2','3'),('3','2')]:
                        samples['CBM'+suffix]=([s+suffix for s in MAIN],controls)
                        # Check whether controlling the opposite animal's measured endpoints
                        # changes associations. No current-animal mean T or H controls here.
                        samples['opposite_CBM'+suffix]=([s+suffix for s in MAIN],
                            baseline(spec,'opposite')+['T'+other,'H'+other])
                for sample,(variables,ctrl) in samples.items():
                    b,cond=fit(m,fields,ctrl,variables)
                    params=dict(**attr,sample=sample)
                    condition.append(dict(**params,max_condition=cond))
                    bavg=b.mean(axis=-1)
                    tags=MAIN if sample!='shift' else NEGATIVE
                    flatten(slopes,bavg,[tags,YLAB],['variable','outcome'],params,exact)
                    if sample=='mean':
                        by[spec,group,model]=bavg
                        for i,key in enumerate(SPLITS):
                            ix=pd.MultiIndex.from_product([tags,YLAB,SUFFIXES],names=['variable','outcome','sex'])
                            tmp=pd.DataFrame(dict(value=b[i,0].ravel()),index=ix).reset_index()
                            poolrows.append(tmp.assign(**params,split=key,early_held=3-int(key[0]),adult_held=3-int(key[1])))
                    if not exact and model in ['quality','screen'] and sample in ['mean','shift']:
                        pred=predict(per,fields,ctrl,variables)
                        flatten(scores,pred,[YLAB,['base','plus_strand','increment']],
                                ['outcome','model_score'],params,False)
            print(prefix,spec,group,meta,flush=True)
    for (spec,group,model),z in by.items():
        for a,b in [('gain','loss'),('gain_both','gain_neither'),
                    ('gain_ac_loss','gain_ac'),('loss_ac_loss','loss_ac'),('loss_ac_loss','gain_ac_loss')]:
            if a!=group:continue
            delta=z-by[spec,b,model]
            flatten(gap,delta,[MAIN,YLAB],['variable','outcome'],
                    dict(version=spec,model=model,comparison=a+'_minus_'+b),exact)
    def save(frames,suffix):
        result=pd.concat(frames,ignore_index=True)
        write(result,TAB/(prefix+'_'+suffix+'.tsv.gz'),float_format='%.10g')
        return result
    q=save(slopes,'effects')
    save(gap,'differences')
    save(poolrows,'individual')
    save(reliability_rows,'reliability')
    write(pd.DataFrame(condition),TAB/(prefix+'_conditioning.tsv'))
    if not exact:save(scores,'predict')
    panel=q[q['sample'].eq('mean')&q.model.eq('quality')&q.outcome.isin(
        ['total_normal','total_adult','total_P12','total_interaction','H_adult'])]
    print(panel.pivot(index=['version','group','variable'],columns='outcome',values='value').round(4).to_string())


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('mode',choices=['phenotype','exact_words'])
    summarize(p.parse_args().mode)
