# investigations/polycomb/code/tri_prediction.py
"""How much is predicted by H3K36me3 and how much by the other two methyl marks?"""
import argparse

import numpy as np
import pandas as pd

from helpers import AUTO,TAB,read,write
from me1_prediction import select,variables,centers,held,groups,errors,quality,DRAWS,OPPOSITE
from tri_positions import measurements

PAIRS=[('core','original'),('original','control'),('control','all'),
       ('core','other'),('other','all'),('without_k36','all'),('without_me1','all')]


def inputs(stage,scope):
    each='blocks' if scope=='within_inner' else 'genes'
    path='me1_within_'+stage+'_data' if each=='blocks' else 'me1_gene_'+stage+'_features'
    tab=read(TAB/(path+'.tsv.gz'))
    z=read(TAB/f'tri_positions_{each}.tsv.gz')
    keys=['id','chrom','block','bp'] if each=='blocks' else ['id','chrom','retained_bp']
    assert z[keys].equals(tab[keys])
    gen=read(TAB/'tri_positions_genes.tsv.gz')
    tab['has_peak']=gen.set_index('id').loc[tab.id,'ever'].to_numpy()
    for kind,x in measurements(z):
        tab['tri_base_'+kind]=x[:,:6].mean(axis=1)
        tab['tri_change_'+kind]=(x[:,6:]-x[:,:6]).mean(axis=1)
        tab['tri_negative_'+kind]=(x<0).sum(axis=1)
    return select(tab,scope)


def compare(d,w,scope,outcome,version,variant,stage,subset,previous):
    # When the H3K27me3 response is assessed in one library half, any
    # subtraction from the proxy must use the other half.
    if outcome=='adult' and variant!='intact':
        assert version in OPPOSITE and variant==OPPOSITE[version]
    base,target=variables(d,scope,outcome,version)
    prefix='core' if stage=='initial' else 'reference'
    original='complete' if stage=='initial' else 'reference_complete'
    x0=base[prefix]
    mod=base[original]
    add=['tri_base_'+variant,'tri_change_'+variant]
    terms={'core':x0,'original':mod,'control':mod+add[:1],
           'without_me1':x0+['k36_effect']+add,'without_k36':x0+['me1_effect']+add,
           'other':x0+add,'all':mod+add}
    for k,cols in terms.items():
        assert len(set(cols))==len(cols) and target not in cols
    for a,b in PAIRS:
        assert set(terms[a])<set(terms[b])
    cols=list(dict.fromkeys([target]+terms['all']))
    u=centers(d,cols,scope=='within_inner')
    y=u[target].to_numpy()
    chromosomes=groups(d)
    assert set(chromosomes)==set(range(19))
    key=dict(scope=scope,outcome=outcome,version=version,proxy=variant,subset=subset,
             n=len(d),genes=d.id.nunique(),response=target)
    summary=[];coeff=[];draws={};byfold=[]
    baseline=None
    for name,features in terms.items():
        estimate,ref,rows=held(u,features,y,w,chromosomes)
        e=errors(y,estimate,w,chromosomes)
        null=errors(y,ref,w,chromosomes)
        if baseline is None:
            baseline=null
        np.testing.assert_allclose(null,baseline,atol=1.e-9)
        draws[name]=e
        q=quality(e,null)
        if subset=='all' and name in ['core','original']:
            tag=prefix if name=='core' else original
            expect=previous[(previous.scope==scope)&(previous.version==version)&
                            (previous.outcome==outcome)&(previous.model==tag)].Q2.item()
            np.testing.assert_allclose(expect,q['Q2'],atol=1.e-9)
        summary.append(dict(**key,model=name,n_features=len(features),**q))
        coeff.extend(dict(**key,model=name,**row) for row in rows)
        byfold.extend(dict(**key,model=name,chrom=c,error=e[j],null=null[j]) for j,c in enumerate(AUTO))
    contrast=[];deletions={}
    for name,full in PAIRS:
        gain=draws[name]-draws[full]
        diff=gain.sum()/baseline.sum()
        trials=(DRAWS@gain)/(DRAWS@baseline)
        low,high=np.quantile(trials,[.025,.975])
        contrast.append(dict(**key,smaller=name,larger=full,delta=diff,low=low,high=high,
                             better=(gain>0.).sum(),worse=(gain<0.).sum()))
        deletions[name,full]=(diff,trials)
    return summary,contrast,coeff,byfold,deletions


def run(stage):
    previous=read(TAB/f'me1_prediction_{stage}_summary.tsv')
    summaries=[];increments=[];coef=[];folds=[];details=[];selection=[]
    for scope in ['long','within_inner']:
        table,wt=inputs(stage,scope)
        tests=[('adult','pooled',['intact']),('adult','A',['intact','B']),('adult','B',['intact','A'])]
        if scope=='long':
            tests.append(('RNA','pooled',['intact','A','B']))
        earlier={}
        for subset in ['all','no_peak']:
            ok=np.ones(len(table),bool) if subset=='all' else ~table.has_peak.to_numpy()
            d=table[ok].reset_index(drop=True);w=wt[ok]/wt[ok].sum()
            assert d.id.nunique()>100 and set(d.chrom)==set(AUTO)
            for variant in ['intact','A','B']:
                x=d['tri_change_'+variant].to_numpy()
                y=d['tri_base_'+variant].to_numpy()
                r=d.tri_change_intact.corr(pd.Series(x),method='spearman')
                details.append(dict(scope=scope,subset=subset,n=len(d),genes=d.id.nunique(),proxy=variant,
                               negative=d['tri_negative_'+variant].sum(),fraction_negative=d['tri_negative_'+variant].mean()/12.,
                               rho_original=r,mean_baseline=w@y,mean_change=w@x))
            for outcome,version,variants in tests:
                for variant in variants:
                    a,b,c,f,q=compare(d,w,scope,outcome,version,variant,stage,subset,previous)
                    summaries.extend(a);increments.extend(b);coef.extend(c);folds.extend(f)
                    related=(outcome,version,variant)
                    if subset=='all':
                        earlier[related]=q
                    else:
                        for (left,right),(v,z) in q.items():
                            original,boot=earlier[related][left,right]
                            low,high=np.quantile(z-boot,[.025,.975])
                            selection.append(dict(scope=scope,outcome=outcome,version=version,proxy=variant,
                                smaller=left,larger=right,original=original,no_peak=v,delta=v-original,low=low,high=high))
                    print('Fit',scope,subset,outcome,version,variant,'n',len(d),'Q2 all',a[-1]['Q2'],flush=True)
    prefix='tri_prediction_'+stage+'_'
    for metric,values in [('summary',summaries),('increments',increments),('coefficients',coef),
                          ('folds',folds),('profile',details),('selection',selection)]:
        write(pd.DataFrame(values),TAB/(prefix+metric+('.tsv.gz' if metric in ['coefficients','folds'] else '.tsv')))
    z=pd.DataFrame(increments)
    print(z[(z.subset=='all')&(z.version=='pooled')&(z.proxy=='intact')][
        ['scope','outcome','smaller','larger','delta','low','high','better']].round(5).to_string(index=False))


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('stage',choices=['initial','all'])
    run(p.parse_args().stage)
