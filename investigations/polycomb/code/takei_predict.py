# investigations/polycomb/code/takei_predict.py
"""Chromosome-held-out spatial comparisons at fixed regions and nested H2AK119ub gain sites."""
import argparse
import numpy as np
import pandas as pd
from scipy import stats
from sklearn.linear_model import Ridge
from sklearn.preprocessing import StandardScaler

from helpers import AUTO, TAB, read, write
from takei_association import (MAIN, ACTIVE, REPRESSIVE, SEQUENCE, BASELINE, NORMAL,
                               TARGETS, CELLS, supported, load_profile)
from k36split import k36matrix
from regional_measures import matched

TARGETS_COMMON=['me3_d','early_me3_d','age_interaction','k36me2_d','rna_d']


def regional(mode):
    x=supported(load_profile(mode))
    # Do not include H3K27me3 measured in the Bap1 samples as a baseline, since
    # these same control libraries enter the age-specific response calculation.
    fields={'minimal':SEQUENCE,'context':BASELINE,'normal':NORMAL,
            'joint':NORMAL+['ub_d','ac_d','atac_d','early_ub_c','early_ub_d','early_ac_c','early_ac_d']}
    return x,fields


def sites(mode):
    # Couple a 200-kb imaging measurement to a site only if the entire 4,001-bp
    # assessment window is in the same complete region. The one-per-bin cohort
    # preserves study eligibility but removes sharing of the imaging value.
    d=matched('primary').copy()
    assert len(d)==4752
    m=k36matrix(d,'k36me2',add4=True)
    d['k36me2_d']=(m[:,1]-m[:,0]).mean(axis=1)
    d['bin_id']=d.chrom+'-g'+(d.center//200000).astype(str)
    d['whole']=((d.center-2000)//200000)==((d.center+2000)//200000)
    d['early_me3_d']=d.e_me3_d
    d['age_interaction']=d.me3_d-d.e_me3_d
    d['rna_d']=d.rna_cov_change
    mask=read(TAB/'visibility_summit.tsv.gz')[['landmark','fraction','usable180']]
    d=d.merge(mask,on='landmark',how='left',validate='1:1')
    atlas=supported(load_profile(mode))
    image=[c+'_'+k for c in CELLS for k in MAIN]
    atlas=atlas[['bin_id','start','end','chrom','hidden','P7','P21','P21_ac','P21_k36',*image]].rename(
        columns={'start':'block_start','end':'block_end','chrom':'block_chrom','P7':'b7','P21':'b21',
                 'P21_ac':'b21_ac','P21_k36':'b21_K36'})
    d=d[d.whole&d.bin_id.isin(atlas.bin_id)].merge(atlas,on='bin_id',how='left',validate='m:1')
    assert d.chrom.equals(d.block_chrom)
    assert ((d.center-2000>=d.block_start)&(d.center+2001<=d.block_end)).all()
    variables=['gc','lnref','lnwidth','lntss','protein_body','cgi','fraction','usable180','hidden']
    baseline=variables+['pc_c','rna_cov_mean','atac_c','ub_c','ac_c']
    external=baseline+['center_P7','center_P21','center_P21_ac','center_P21_k36','b7','b21','b21_ac','b21_K36']
    fields={'minimal':variables,'context':baseline,'normal':external,
            'joint':external+['Fold','ub_d','ac_d','atac_d','e_ac_c','e_ub_c','e_ac_d','e_ub_d','n_ac_d','n_ub_d']}
    base=d.dropna(subset=fields['joint']+TARGETS_COMMON+['focal_d']).copy()
    assert base.landmark.is_unique and base.bin_id.notna().all()
    top=base.sort_values(['ac_c','center'],ascending=[False,True]).drop_duplicates('bin_id',keep='first')
    print('complete intrabin',len(base),'regions',len(top),'new',base.relative_new.sum(),top.relative_new.sum(),flush=True)
    return base.reset_index(drop=True),top.reset_index(drop=True),fields


def setups(terms):
    result={'baseline':terms}
    def add(tag,cell,variables):
        result[tag]=terms+[cell+'_'+k for k in variables]
    for age in CELLS:
        for tag,fields in [('all',MAIN),('K27me2',['H3K27me2']),('K27me3',['H3K27me3']),
                    ('K27',['H3K27me2','H3K27me3']),('active',ACTIVE),('repressive',REPRESSIVE)]:
            add(age+'_'+tag,age,fields)
    base='Granule'
    for field in MAIN:
        add('without_'+field,base,[k for k in MAIN if k!=field])
    result['other_cells']=terms+[c+'_'+k for c in CELLS[1:] for k in MAIN]
    result['all_cells']=result['other_cells']+[base+'_'+k for k in MAIN]
    for k,v in result.items():
        assert len(v)==len(set(v)) and set(v).isdisjoint(TARGETS_COMMON+['focal_d'])
    return result


def contrasts():
    for cell in CELLS:
        for tag in ['all','K27me2','K27me3','K27','active','repressive']:
            yield cell+'_'+tag,'baseline'
        yield cell+'_K27',cell+'_K27me3'
        yield cell+'_K27',cell+'_K27me2'
    for field in MAIN:
        yield 'Granule_all','without_'+field
    for cell in CELLS[1:]:
        for tag in ['all','K27me2','K27','active','repressive']:
            yield 'Granule_'+tag,cell+'_'+tag
    yield 'all_cells','other_cells'
    yield 'all_cells','Granule_all'


def fit(x,y,train,test):
    norm=StandardScaler().fit(x[train])
    a=norm.transform(x[train])
    b=norm.transform(x[test])
    model=Ridge(alpha=.03*train.sum(),solver='cholesky').fit(a,y[train])
    return model.predict(b)


def scores(d,model_map,targets,metadata):
    chrom=d.chrom.to_numpy()
    assert set(chrom)==set(AUTO)
    y=d[targets].to_numpy(dtype='f8')
    assert np.isfinite(y).all()
    # Store chromosome sums of errors so all model changes are evaluated on
    # the same omitted chromosomes and observations.
    errors={};reserved={};examples=[]
    train_set=~d.held.to_numpy()
    squared=np.stack([((y-y.mean(axis=0))**2)[chrom==c].sum(axis=0) for c in AUTO])
    for key,cols in model_map.items():
        x=d[cols].to_numpy(dtype='f8')
        assert np.isfinite(x).all()
        evaluated=np.empty_like(y)
        for c in AUTO:
            hit=chrom==c
            evaluated[hit]=fit(x,y,~hit,hit)
        loss=(y-evaluated)**2
        errors[key]=np.stack([loss[chrom==c].sum(axis=0) for c in AUTO])
        pred=fit(x,y,train_set,~train_set)
        reserved[key]=((y[~train_set]-pred)**2).sum(axis=0)
        if key in ('baseline','Granule_all','Bergmann_all','Purkinje_all','without_H3K27me2'):
            identity=d[['bin_id','chrom','held']].copy()
            if 'landmark' in d:
                identity['landmark']=d.landmark
            observed=identity.assign(**metadata,model=key)
            for j,label in enumerate(targets):
                observed[label]=y[:,j]
                observed['pred_'+label]=evaluated[:,j]
            examples.append(observed)
    denom=((y[~train_set]-y[~train_set].mean(axis=0))**2).sum(axis=0)
    assert denom.min()>0 and squared.sum(axis=0).min()>0
    # The interval describes genomic stability of the observed test errors. Refitting after
    # every bootstrap would answer a different question about uncertainty in the models.
    rng=np.random.default_rng(51247)
    draws=rng.multinomial(len(AUTO),np.full(len(AUTO),1/len(AUTO)),size=4000)
    scale=draws@squared
    rows=[];by_chrom=[]
    for first,second in contrasts():
        diff=errors[second]-errors[first]
        value=diff.sum(axis=0)/squared.sum(axis=0)
        distribution=(draws@diff)/scale
        intervals=np.quantile(distribution,[.025,.975],axis=0)
        prior=1-errors[second].sum(axis=0)/squared.sum(axis=0)
        after=1-errors[first].sum(axis=0)/squared.sum(axis=0)
        np.testing.assert_allclose(value,after-prior,atol=1e-9)
        for j,label in enumerate(targets):
            key=dict(**metadata,target=label,first=first,second=second)
            rows.append(dict(**key,n=len(y),n_bins=d.bin_id.nunique(),n_held=(~train_set).sum(),
               baseline=prior[j],q2=after[j],delta=value[j],low=intervals[0,j],high=intervals[1,j],
               improved=(diff[:,j]>0).sum(),held_delta=(reserved[second][j]-reserved[first][j])/denom[j]))
            for i,c in enumerate(AUTO):
                by_chrom.append(dict(**key,chrom=c,n=np.sum(chrom==c),error1=errors[first][i,j],
                         error2=errors[second][i,j],sum_squares=squared[i,j]))
    return pd.DataFrame(rows),pd.DataFrame(by_chrom),pd.concat(examples,ignore_index=True)


def main(mode):
    a,f=regional(mode)
    x,y,g=sites(mode)
    results=[];chrom=[];trace=[]
    for name,d,methods in [('regional',a,f),('sites',x,g),('single',y,g)]:
        targets=TARGETS_COMMON if name=='regional' else TARGETS_COMMON+['focal_d']
        for code,fields in methods.items():
            print(mode,name,code,len(d),flush=True)
            m=setups(fields)
            z,w,t=scores(d,m,targets,dict(profile=mode,population=name,adjust=code))
            results.append(z)
            chrom.append(w)
            if code in ['context','joint']:
                trace.append(t)
            row=z[(z.target=='me3_d')&(z['first']=='Granule_all')&z['second'].isin(
                   ['baseline','Bergmann_all','Purkinje_all','without_H3K27me2','without_H3K27me3'])]
            print(row[['second','baseline','q2','delta','low','high','improved','held_delta']].round(4).to_string(index=False),flush=True)
    for name,blocks in [('models',results),('errors',chrom),('fitted',trace)]:
        write(pd.concat(blocks,ignore_index=True),TAB/f'takei_{mode}_{name}.tsv.gz')


if __name__=='__main__':
    args=argparse.ArgumentParser()
    args.add_argument('profile',choices=['median','fraction'])
    main(args.parse_args().profile)
