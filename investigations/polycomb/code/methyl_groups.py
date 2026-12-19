# investigations/polycomb/code/methyl_groups.py
"""Four-way comparison of H3K27me1 and H3K36me2 responses at active H2AK119ub gain summits."""
import argparse

import numpy as np
import pandas as pd

from condition_counts import coverage
from cross_design import NoSupport,balance,direct_test
from k36_six import pairs,assay_panels
from helpers import TAB,read,write
from me1_forecast import load_panel,signals
from window_rna_test import counts as window_rna

ARM=['lowM_lowK','lowM_highK','highM_lowK','highM_highK']
COMMON=['ub_c','ub_d','Fold','Conc_ctrl','n_ub_c','n_ub_d','ac_c','ac_d','n_ac_c','n_ac_d',
        'atac_c','lnwidth','gc','lnref','hidden','lntss','protein_body','cgi','baseline_k',
        'initial_rna','window_ctrl']
SQUARED=['ub_c','ub_d','ac_c','ac_d','atac_c','gc','hidden','initial_rna','baseline_k','baseline_m']


def preparation():
    d=load_panel()
    mask=read(TAB/'mask_units.tsv.gz')
    d['hidden']=coverage(d,'summit','center',mask)
    d['baseline_k']=0.
    main,values,_,_=window_rna()
    idx=pd.Index(main.landmark).get_indexer(d.landmark)
    assert np.min(idx)>=0
    np.testing.assert_array_equal(main.chrom.to_numpy()[idx],d.chrom)
    d['window_ctrl']=np.log2(.25+values[idx][:,[0,1,3]]).mean(axis=1)
    info,z,y=signals(d,'me1','map30')
    assert info.age.to_list()==['P63','P63','P78','P78']*2
    m=np.log2(.25+y).reshape(len(d),2,4)
    k=assay_panels(d)['k36me2']
    assert k.shape==(len(d),2,6)
    assert np.isfinite(d[COMMON].to_numpy(dtype='f8')).all()
    assert len(d)==4752 and d.landmark.is_unique
    return d,m,k


def config(x,kind):
    if kind=='raw':
        return [],[],[]
    shared=COMMON.copy()
    if kind in ['baseline','second']:
        shared+=['baseline_m']
    if kind=='second':
        for k in SQUARED:
            x[k+'_sq']=x[k]**2
            shared.append(k+'_sq')
        x['ac_by_ub']=x.ac_d*x.ub_d
        shared.append('ac_by_ub')
    assert not any('me3' in k for k in shared)
    return shared,['selected_m','selected_m_sq'],['selected_k','selected_k_sq']


def tag(ii):
    return ','.join(str(i+1) for i in ii)


def nominate(d,m,k,definition):
    for choice in ['P63','P78']:
        select=np.array([0,1] if choice=='P63' else [2,3])
        verify=np.setdiff1d(np.arange(4),select)
        for split,(assign,baseline,hold) in enumerate(pairs('balanced')):
            x=d[COMMON].copy()
            x['baseline_m']=m[:,0,select].mean(axis=1)
            x['selected_m']=(m[:,1,select]-m[:,0,select]).mean(axis=1)
            x['checked_m']=(m[:,1,verify]-m[:,0,verify]).mean(axis=1)
            x['held_control_m']=m[:,0,verify].mean(axis=1)
            x['baseline_k']=k[:,0,baseline].mean(axis=1)
            x['selected_k']=(k[:,1,assign]-k[:,0,assign]).mean(axis=1)
            x['checked_k']=(k[:,1,hold]-k[:,0,hold]).mean(axis=1)
            x['held_control_k']=k[:,0,hold].mean(axis=1)
            a=x.selected_m.median() if definition=='median' else 0.
            b=x.selected_k.median() if definition=='median' else 0.
            for mark in ['selected_m','selected_k']:
                x[mark+'_sq']=x[mark]**2
            group=2*x.selected_m.gt(a).astype(int)+x.selected_k.gt(b).astype(int)
            setting=dict(assignment=choice,split=split,cut_m=a,cut_k=b,
                         assign_k=tag(assign),baseline_k_ids=tag(baseline),verify_k=tag(hold))
            yield x,group.to_numpy(),setting


def run(definition):
    d,m,k=preparation()
    schemes=['raw','base','baseline','second']
    support=[];means=[];miss=[];weights=[];stress=[]
    terms=['selected_m','selected_k','checked_m','checked_k','baseline_m','baseline_k','held_control_m','held_control_k',
           'ub_d','ac_d','ub_c','ac_c','hidden','atac_c','initial_rna','window_ctrl']
    plans={(name,fold):[] for name in schemes for fold in ['P63','P78']}
    for x,group,selected in nominate(d,m,k,definition):
        if selected['split']==0:
            direct_test(x,group)
            weights.append(pd.DataFrame(dict(landmark=d.landmark,group=group,
                           me1=x.selected_m,k36=x.selected_k)).assign(**selected))
        for name in schemes:
            stamp=dict(method=name,**selected)
            common,one,two=config(x,name)
            try:
                result=balance(x,group,common,one,two,min_ess=40.)
            except NoSupport as e:
                miss.append({**stamp,'error':str(e)})
                print('unsupported',name,selected,str(e),flush=True)
                continue
            w=result.weights
            plans[name,selected['assignment']].append(w)
            size=1./(w*w).sum(axis=0)
            support.append({**stamp,**result.status})
            values=w.T@x[terms].to_numpy(dtype='f8')
            for j,arm in enumerate(ARM):
                means.append(dict(**stamp,group=arm,raw_n=int((group==j).sum()),ess=size[j],
                                  **dict(zip(terms,values[j],strict=True))))
            if len(result.constraints):
                b=result.constraints
                stress.append(dict(**stamp,raw=b.raw.abs().max(),balance=b.matched.abs().max(),
                           largest=b.variable.iat[np.argmax(np.abs(b.raw.to_numpy()))]))
        if selected['split']%10==0:
            print(definition,selected['assignment'],selected['split'],len(support),'supported',len(miss),'failed',flush=True)
    summary=pd.DataFrame(means)
    aggregated=[]
    for method in schemes:
        bydate=[]
        for collection in ['P63','P78']:
            v=plans[method,collection]
            if len(v)!=36:
                print('no combined set',method,collection,len(v),flush=True)
                continue
            w=np.mean(v,axis=0)
            np.testing.assert_allclose(w.sum(axis=0),1.,atol=1.e-8)
            bydate.append(w)
            aggregated.append(pd.DataFrame(w,columns=ARM).assign(landmark=d.landmark,method=method,nomination=collection))
        if len(bydate)==2:
            v=np.mean(bydate,axis=0)
            np.testing.assert_allclose(v.sum(axis=0),1.,atol=1.e-8)
            aggregated.append(pd.DataFrame(v,columns=ARM).assign(landmark=d.landmark,method=method,nomination='combined'))
    wtable=pd.concat(aggregated,ignore_index=True)
    bad=pd.DataFrame(miss) if miss else pd.DataFrame(columns=['method','assignment','split','error'])
    ref='methyl_groups_'+definition+'_'
    for name,table in [('means',summary),('support',pd.DataFrame(support)),('failed',bad),('balance',pd.DataFrame(stress)),
          ('first_assignment',pd.concat(weights,ignore_index=True)),('weights',wtable)]:
        suffix='.tsv.gz' if name in ['first_assignment','weights'] else '.tsv'
        write(table,TAB/(ref+name+suffix))
    print(summary.groupby(['method','group'])[['raw_n','ess',*terms]].mean().round(4).to_string())


if __name__=='__main__':
    a=argparse.ArgumentParser()
    a.add_argument('definition',choices=['median','zero'])
    run(a.parse_args().definition)

