# investigations/polycomb/code/me1_prediction.py
"""Estimate incremental prediction at new loci in the same samples, separating between- and within-gene information."""
import argparse

import numpy as np
import pandas as pd
from scipy.stats import t

from coding_joint import interval,PRIMARY
from helpers import AUTO,TAB,read,write
from me1_within import HALVES,OPPOSITE

SEED=306572
DRAWS=np.random.default_rng(SEED).multinomial(19,np.ones(19)/19,size=5000)


def select(data,scope):
    if scope.startswith('within'):
        flag=data.expressed.copy()
        if scope=='within_inner':
            flag &= data.internal
        v=data[flag].copy()
        size=v.groupby('id').block.transform('size')
        u=v[size>=2].reset_index(drop=True)
        w=1./u.groupby('id').block.transform('size').to_numpy()
        assert np.isclose(w.sum(),u.id.nunique())
        u['first']=u.ordinal.eq(1).astype(float)
        u['last']=u.ordinal.eq(u.n_full).astype(float)
        u['ln_clean']=np.log(u.bp)
    else:
        measured=data.me1_fit.notna()&data.adult_fit.notna()
        long=data.gene_bp.ge(100000)
        tests={'long':measured&long&data.expressed,
               'short':measured&~long&data.expressed,
               'measured':measured,
               'p12_ctrl_long':long&data.paired_rna&data.p12_RNA_ctrl.ge(np.log2(100.5)),
               'unselected_long':long}
        u=data[tests[scope]].reset_index(drop=True)
        w=np.ones(len(u))
        if scope in ['long','short','measured']:
            assert len(u)=={'long':1471,'short':5999,'measured':17332}[scope]
        if scope=='unselected_long':
            assert len(u)==2260
    assert set(u.chrom)==set(AUTO) and len(u)>=100
    return u,w/w.sum()


def variables(d,scope,target,variant):
    within=scope.startswith('within')
    adult=target=='adult'
    expressed=scope in ['long','short','p12_ctrl_long']
    split=variant in HALVES
    if target=='RNA':
        assert expressed and variant=='pooled'
    elif split:
        assert scope in ['long','within_inner']
    else:
        assert adult
    # Each sequence feature describes the same eligible bases. A within-gene
    # transform removes all gene constants, including gene length and RNA.
    basic=['GC','CG','hidden','ln_clean']
    if within:
        basic+=['midpoint']
        if scope=='within':
            basic+=['first','last']
    else:
        basic+=['ln_bp','fraction']
    if expressed:
        basic+=['p12_RNA_ctrl']
        if adult:
            basic+=['adult_RNA_ctrl']
    early=['early_ctrl','early_effect']
    if expressed:
        early+=['early_lfc']
    if variant in HALVES:
        adj=OPPOSITE[variant]
        base=['adult_ctrl_'+adj] if within else ['adult_baseline_'+adj]
        endpoint='adult_effect_'+variant
    elif target=='RNA':
        base=['adult_ctrl']
        endpoint='adult_lfc'
    elif variant=='fit':
        assert scope in ['long','short','measured']
        base=[]
        endpoint='adult_fit'
    else:
        assert variant=='pooled'
        endpoint='adult_effect'
        base=[]
    mea='me1_fit' if variant=='fit' else 'me1_effect'
    k36='k36_effect'
    activity=['ac_ctrl','ac_effect']
    if 'ub_ctrl' in d:
        activity+=['ub_ctrl','ub_effect']
    if expressed and adult:
        activity+=['adult_lfc']
    if target=='RNA':
        activity+=['adult_effect']
    normal=['normal_ctrl','normal_effect'] if 'normal_ctrl' in d else []
    controls=basic+base+['early_ctrl','ac_ctrl','me1_ctrl','k36_ctrl']
    if 'ub_ctrl' in d:
        controls+=['ub_ctrl']
    early_and_activity=basic+base+early+activity
    core=early_and_activity+['me1_ctrl','k36_ctrl']
    models={'me1':[mea],'k36':[k36],'both':[mea,k36],'genomic':basic,
            'controls':controls,'control_me1':controls+[mea],'control_k36':controls+[k36],
            'control_both':controls+[mea,k36],
            'response':early_and_activity,'core':core,'core_me1':core+[mea],'core_k36':core+[k36],
            'complete':core+[mea,k36]}
    if normal:
        models.update(reference=core+normal,reference_me1=core+normal+[mea],
                     reference_k36=core+normal+[k36],reference_complete=core+normal+[mea,k36])
    if adult and expressed:
        # RNA response is a simultaneous outcome, excluded from this model.
        no=[f for f in core if f!='adult_lfc']
        models.update(no_rna=no,no_rna_both=no+[mea,k36])
    if expressed and not split:
        models['early']=basic+early
        if not within:
            for test in ['males','females','drop4']:
                fixed=[k for k in core if k!='k36_ctrl']+['k36_ctrl_'+test]
                models['restricted_'+test]=fixed+[mea,'k36_effect_'+test]
    if not split:
        # Both collection-specific me1 responses are tested separately against
        # the same outcomes. This is a sensitivity, not two independent tests.
        for tag in HALVES:
            keys=core.copy()
            i=keys.index('me1_ctrl')
            keys[i]='me1_ctrl_'+tag if within else 'me1_baseline_'+tag
            models['date_'+tag]=keys+[k36,'me1_effect_'+tag]
    for name,features in models.items():
        assert len(set(features))==len(features) and endpoint not in features
        assert set(features)<=set(d.columns),(scope,target,variant,name,set(features)-set(d.columns))
    return models,endpoint


def centers(d,fields,within):
    z=d[fields].astype('f8')
    assert np.isfinite(z.to_numpy()).all()
    if within:
        z=z-z.groupby(d.id).transform('mean')
        assert z.groupby(d.id).mean().abs().max().max()<1.e-9
    return z


def estimate(x,y,w):
    # Standardization occurs on the training fold. Return coefficients on the
    # original log or fraction scale, plus the original intercept.
    weights=w/w.sum()
    x0=weights@x
    mu=weights@y
    scale=np.sqrt(weights@((x-x0)**2))
    if np.any(scale<1.e-12):
        raise ValueError(('zero variance at',np.flatnonzero(scale<1.e-12)))
    a=(x-x0)/scale
    root=np.sqrt(weights)
    beta,_,rank,_=np.linalg.lstsq(a*root[:,None],(y-mu)*root,rcond=None)
    if rank!=a.shape[1]:
        raise ValueError(('rank deficient',rank,a.shape))
    slope=beta/scale
    intercept=mu-x0@slope
    return slope,intercept,mu


def groups(d):
    return pd.Index(AUTO).get_indexer(d.chrom)


def errors(y,pr,w,g):
    return np.bincount(g,weights=w*(y-pr)**2,minlength=19)


def quality(err,baseline):
    main=1.-err.sum()/baseline.sum()
    draws=1.-(DRAWS@err)/(DRAWS@baseline)
    assert np.isfinite(draws).all()
    lo,hi=np.quantile(draws,[.025,.975])
    return dict(Q2=main,chr_lo=lo,chr_hi=hi,rmse=np.sqrt(err.sum()),sd0=np.sqrt(baseline.sum()))


def held(data,fields,y,w,g):
    x=data[fields].to_numpy()
    out=np.full(len(y),np.nan)
    reference=np.full(len(y),np.nan)
    omission=[]
    for j in range(19):
        test=g==j
        train=~test
        slopes,intercept,mean=estimate(x[train],y[train],w[train])
        out[test]=x[test]@slopes+intercept
        reference[test]=mean
        omission.append(slopes)
    assert np.isfinite(out+reference).all()
    full,offset,_=estimate(x,y,w)
    loo=np.asarray(omission)
    terms=[]
    for j,f in enumerate(fields):
        lo,hi=interval(full[j],loo[:,j])
        terms.append(dict(feature=f,coefficient=full[j],low=lo,high=hi,min_fold=loo[:,j].min(),max_fold=loo[:,j].max()))
    return out,reference,terms


def nested(models):
    for parent,contrast in [('me1','both'),('k36','both'),('genomic','controls'),
          ('controls','control_me1'),('controls','control_k36'),('controls','control_both'),
          ('response','core'),('core','core_me1'),('core','core_k36'),('core','complete'),
          ('core_me1','complete'),('core_k36','complete'),('core','reference'),
          ('reference','reference_me1'),('reference','reference_k36'),('reference','reference_complete'),
          ('reference_me1','reference_complete'),('reference_k36','reference_complete'),
          ('complete','reference_complete'),('no_rna','no_rna_both'),('no_rna_both','complete')]:
        if parent in models and contrast in models:
            assert set(models[parent])<set(models[contrast])
            yield parent,contrast


def fit(d,w,key,summary,coef,folds,contrasts,points):
    scope=key['scope'];target=key['outcome'];variant=key['version']
    within=scope.startswith('within')
    models,endpoint=variables(d,scope,target,variant)
    fields=list(dict.fromkeys([endpoint]+[f for values in models.values() for f in values]))
    z=centers(d,fields,within)
    y=z[endpoint].to_numpy()
    g=groups(d)
    assert g.min()>=0
    base=dict(**key,n=len(d),genes=d.id.nunique(),endpoint=endpoint)
    err={}
    export=d[['id','chrom']+(['block'] if within else [])].copy()
    export['observed']=y
    export['weight']=w
    for label,terms in models.items():
        yh,ref,rows=held(z,terms,y,w,g)
        if within:
            np.testing.assert_allclose(ref,0.,atol=1.e-8)
        obs=errors(y,yh,w,g)
        null=errors(y,ref,w,g)
        info=quality(obs,null)
        if label=='me1':
            baseline=null
            export['held_mean']=ref
        else:
            np.testing.assert_allclose(baseline,null,atol=1.e-8)
        err[label]=obs
        summary.append(dict(**base,model=label,features=len(terms),**info))
        coef.extend([{**key,'model':label,**a} for a in rows])
        for j,c in enumerate(AUTO):
            folds.append(dict(**key,model=label,chrom=c,n=(g==j).sum(),error=obs[j],null=null[j]))
        if label in ['me1','k36','early','both','controls','core','core_me1','core_k36','complete','reference_complete']:
            export[label]=yh
    for left,right in nested(models):
        change=err[left]-err[right]
        boot=(DRAWS@change)/(DRAWS@baseline)
        lo,hi=np.quantile(boot,[.025,.975])
        contrasts.append(dict(**base,reduced=left,full=right,delta=change.sum()/baseline.sum(),
                       lower=lo,upper=hi,better=(change>0).sum(),worse=(change<0).sum()))
    if variant=='fit' and target=='adult':
        tag={'long':'long_expressed','short':'short_expressed','measured':'all'}[scope]
        a=read(TAB/'coding_methyl_associations.tsv')
        q=a[(a.model==PRIMARY)&(a.group==tag)&(a.predictor=='me1')&(a.outcome=='adult')]
        np.testing.assert_allclose(q.R2cv.item(),1.-err['me1'].sum()/baseline.sum(),atol=1.e-10)
    if scope in ['long','within','within_inner'] and (variant=='pooled' or (scope=='long' and variant=='fit')):
        points.append(export.assign(**key))
    print('fit',key,len(d),'me1',round(1.-err['me1'].sum()/baseline.sum(),4),
            'complete',round(1.-err['complete'].sum()/baseline.sum(),4),flush=True)


def run(stage):
    source=read(TAB/f'me1_gene_{stage}_features.tsv.gz')
    by_block=read(TAB/f'me1_within_{stage}_data.tsv.gz')
    summary=[];coef=[];folds=[];contrasts=[];points=[]
    for scope in ['long','short','measured','p12_ctrl_long','unselected_long','within','within_inner']:
        x,w=select(by_block if scope.startswith('within') else source,scope)
        tests=[('adult','pooled')]
        if scope in ['long','short','measured']:
            tests.append(('adult','fit'))
        if scope in ['long','short','p12_ctrl_long']:
            tests.append(('RNA','pooled'))
        if scope in ['long','within_inner']:
            tests+=[('adult','A'),('adult','B')]
        for target,version in tests:
            fit(x,w,dict(scope=scope,outcome=target,version=version),summary,coef,folds,contrasts,points)
    q=pd.DataFrame(summary)
    for key,table in [('summary',q),('coefficients',pd.DataFrame(coef)),('comparisons',pd.DataFrame(contrasts)),
               ('folds',pd.DataFrame(folds)),('predictions',pd.concat(points,ignore_index=True))]:
        write(table,TAB/('me1_prediction_'+stage+'_'+key+('.tsv.gz' if key in ['folds','predictions'] else '.tsv')))
    print(q[q.version.eq('pooled')&q.model.isin(['me1','k36','both','core','core_me1','core_k36','complete','reference_complete'])].
          pivot(index=['scope','outcome'],columns='model',values='Q2').round(4).to_string())


if __name__=='__main__':
    a=argparse.ArgumentParser()
    a.add_argument('stage',choices=['initial','ub','normal','all'])
    run(a.parse_args().stage)

