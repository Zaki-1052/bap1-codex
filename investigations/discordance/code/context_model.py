# investigations/discordance/code/context_model.py
"""Held chromosomes and disjoint test sex. Do control profiles predict the shape of the DNA response?"""
from pathlib import Path
from itertools import product
import sys
import numpy as np
import pandas as pd
from sklearn.ensemble import HistGradientBoostingRegressor
from scipy.stats import spearmanr
from regions import BIG,TAB,read,write
DEST=BIG/'context'
MARK=['center1k','outer']
def terms(u):
    seq=['oe','log_nref','gc','visible','exon_bp','coding_body_bp','repeats_bp','log_tss','log_cgi']
    early=['k4_12_ref']+[f'{z}_P12_{k}_C' for z in MARK for k in ['ac','ub','k27']]
    normal=['d4','d8','d14','P7','P60','cre_P07_diff','cre_P14_diff','cre_P63_mature']
    ref=[f'{z}_adult_{k}_C' for z in MARK for k in ['ac','ub','k4','k27','atac','z','ring']]
    dn=[z+'_T'+str(t) for t in [0,8] for z in ['core','mid','outer']]
    dn+=[z+'_H'+str(t) for t in [0,8] for z in ['core','mid','outer']]
    k36=[f'{z}_adult_k36me2_C' for z in MARK]
    cpg=['oe','gc','log_nref']
    young=[f'{z}_P12_{k}_D' for z in MARK for k in ['ac','ub','k27']]
    ub=[f'{z}_adult_ub_D' for z in MARK]
    markers=[f'{z}_adult_{m}_D' for z in MARK for m in ['k4','ring']]
    act=[f'{z}_adult_{m}_D' for z in MARK for m in ['atac','ac']]
    other=[f'{z}_adult_{m}_D' for z in MARK for m in ['z','k27','k36me2']]
    baseline=seq+dn+early+normal+ref+k36
    ox=baseline+young+ub
    allvars=ox+act+markers+other
    models={'cpg_k36':cpg+k36,'DNA':dn,'DNA_cpg_k36':dn+cpg+k36,'early_only':seq+normal+early,
            'control_noK36':baseline[:-2],'control':baseline,'control_early':baseline+young,
            'control_both_U':baseline+ub+[f'{z}_P12_ub_D' for z in MARK],
            'early_U':ox,'plus_KR':ox+markers,'plus_activity':ox+act,'all_except_KR':ox+act+other,
            'all_except_activity':ox+markers+other,'all':allvars}
    for k in models:assert len(models[k])==len(set(models[k]))
    return models

def inputs(fold):
    # Screen controls in both sexes. For the other batch, train outcomes in one
    # sex outside the test chromosomes and score the other sex in those chromosomes.
    x=pd.read_parquet(TAB/'context_input.parquet',use_threads=False)
    screen=fold+1
    col=f'gain{screen}{screen}'
    u=x[x[col]].copy().reset_index(drop=True)
    for stage in [0,8]:
        for zone in ['core','mid','outer']:
            for k in 'TH':
                a=zone+'_'+k
                u['normal_'+a+str(stage)]=.5*(u[a+str(stage+fold)]+u[a+str(stage+fold+2)])
    assert ((u.normal_core_T8-u.normal_core_T0)>19.99998).all()
    for z in ['core','mid','outer']:
        for sex,j in [('F',9-fold),('M',11-fold)]:
            u[z+'_'+sex]=u[z+'_T'+str(j+4)]-u[z+'_T'+str(j)]
    for sex in ['F','M']:u['shape_'+sex]=u['core_'+sex]-u['outer_'+sex]
    models=terms(u)
    # Deliberately create an allow-list to avoid leakage of any held pool field.
    for m,cols in models.items():
        models[m]=[('normal_'+s if s in {z+'_'+k+str(j) for z in ['core','mid','outer'] for k in 'TH' for j in [0,8]} else s) for s in cols]
    assert all(not any(k.endswith(('_F','_M')) for k in cols) for cols in models.values())
    return u,models

def fit(fold,trainsex,outcome,block):
    u,m=inputs(fold)
    sex={'F':'M','M':'F'}[trainsex]
    test=u.x_fold.eq(block)
    train=~test
    assert not set(u.loc[train,'chrom'])&set(u.loc[test,'chrom'])
    dst=u.loc[test,['site','chrom','start','arm','Ub_hi','Ub_size','x_fold']].copy()
    dst['screen']=fold+1
    dst['test_sex']=sex
    dst['outcome']=outcome
    dst['response']=u.loc[test,outcome+'_'+sex]
    dst['other_sex']=u.loc[test,outcome+'_'+trainsex]
    for name,cols in m.items():
        for leave_markers in [False,True]:
            if leave_markers and name not in ['control','control_early','early_U','all']:continue
            keep=train&u.arm.eq('other') if leave_markers else train
            x=u[cols].to_numpy('f8')
            assert not np.isinf(x).any()
            y=u[outcome+'_'+trainsex].to_numpy()
            # Preserve missing normal-reference entries. The estimator learns a
            # separate direction for missing values rather than assuming absence.
            model=HistGradientBoostingRegressor(max_iter=90,learning_rate=.08,max_leaf_nodes=16,min_samples_leaf=100,
                    l2_regularization=1.,early_stopping=False,random_state=8901)
            model.fit(x[keep],y[keep])
            dst[name+('_other' if leave_markers else '')]=model.predict(x[test])
    assert dst.notna().all(axis=None)
    DEST.mkdir(exist_ok=True)
    dest=DEST/f'{fold}_{sex}_{outcome}_{block}.parquet'
    dst.to_parquet(dest,index=False,compression='zstd')
    pd.testing.assert_frame_equal(dst.reset_index(drop=True),pd.read_parquet(dest))
    print(dest.name,len(dst))
if __name__=='__main__':
    fit(int(sys.argv[1]),sys.argv[2],sys.argv[3],int(sys.argv[4]))
