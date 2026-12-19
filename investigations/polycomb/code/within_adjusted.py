# investigations/polycomb/code/within_adjusted.py
"""Match the raw and transformed signal of every measured comparison library, then evaluate held H3K27me3."""
import argparse

import numpy as np
import pandas as pd

from helpers import TAB,read,write
from within_influence import assignments,gene_terms
from within_orientation import balanced,features,nominate,BalanceFailure,PerfectSeparationWarning
from me1_within import HALVES,OPPOSITE,inputs,assess
from side_evidence import chromosome_draws
from within_contribution import records,summary

RULES={'initial':('both',['ac','me1']),'ub':('combined',['ac','me1','ub']),
       'all':('complete',['ac','me1','ub','normal'])}


def individuals(raw,metadata,half,markers):
    columns={}
    for name in ['early','adult',*markers]:
        idx=HALVES[half][:2] if name in ['early','adult'] else np.arange(raw[name].shape[1])
        for i in idx:
            label=metadata[name].key.iat[i]
            v=raw[name][:,i]
            columns[label+'_raw']=v
            columns[label+'_log']=np.log2(.025+v)
    x=pd.DataFrame(columns)
    assert x.columns.is_unique and np.isfinite(x.to_numpy()).all()
    return x


def parts(d,raw,metadata,weights,half):
    q,total=gene_terms(d,weights)
    derived={};out=[]
    for label in ['early','adult']:
        choose=HALVES[OPPOSITE[half]]
        a=total(weights[:,:,None]*raw[label][:,None,choose])
        m=metadata[label].iloc[choose].reset_index(drop=True)
        status,_,_=summary(q,a,m,zero='carry',subset='all')
        derived[label]=status
        out.extend(records(dict(outcome=label,baseline=half),status))
    a=derived['early'];b=derived['adult']
    diff=dict(center=b['center']-a['center'],jack=b['jack']-a['jack'],
              omit=np.vstack([b['omit']-a['center'],b['center']-a['omit']]),
              support={**b['support'],'any_zero':np.nan})
    out.extend(records(dict(outcome='adult_minus_early',baseline=half),diff))
    return out


def run(stage):
    rule,markers=RULES[stage]
    d,raw,meta,logs,_=inputs('map30',stage)
    d['first']=d.ordinal.eq(1)
    d['last']=d.ordinal.eq(d.n_full)
    selected={k:v for k,v in raw.items() if k!='k36'}
    fn=chromosome_draws(d.chrom.to_numpy())
    reports=[];failure=[];qrows=[];matched=[];bins=[];results=[];libraries=[];decomposed=[]
    for half in HALVES:
        direct=individuals(raw,meta,half,markers)
        digest={'summary':[],'library':[]}
        for split,h,l,score,ctrl,check in nominate(d,logs,'internal','k36'):
            small=features(d,ctrl,rule,half,markers,stage)
            for which,x in [('summary',small),('library',pd.concat([small,direct],axis=1))]:
                tag=dict(area='internal',driver='k36',mode='map30',match=rule,
                         balance=which,baseline=half,**split)
                try:
                    w,info=balanced(d,h,l,x)
                except (BalanceFailure,PerfectSeparationWarning) as exc:
                    failure.append(dict(**tag,reason=str(exc)))
                    continue
                digest[which].append(w)
                b=w[:,0]-w[:,1]
                gap=b@direct.to_numpy()
                if which=='library':
                    np.testing.assert_allclose(gap,0.,atol=1.e-7)
                reports.append(dict(**tag,**info,training=b@score,validation=b@check,
                             count_imbalance=np.max(np.abs(gap)),features=len(x.columns)))
                qrows.append(pd.DataFrame(dict(variable=direct.columns,difference=gap)).assign(
                       split=split['split'],baseline=half,balance=which))
                if stage!='all' or which=='library':
                    matched.append(pd.DataFrame(dict(id=d.id.to_numpy()[h],high=d.block.to_numpy()[h],
                            low=d.block.to_numpy()[l],weight=w[h,0],selected_gap=score[h]-score[l],
                            held_gap=check[h]-check[l])).assign(**tag))
        for kind,splits in digest.items():
            if len(splits)!=36:
                print(half,kind,'unsupported full membership',len(splits),'of 36',flush=True)
                continue
            w=np.mean(splits,axis=0)
            if kind=='summary':
                reference=assignments(d,stage,('map30','internal','k36',rule,half))
                np.testing.assert_allclose(w,reference,atol=1.e-9)
            else:
                decomposed.extend(parts(d,raw,meta,w,half))
            keep=w.sum(axis=1)>0
            key=dict(area='internal',driver='k36',mode='map30',match=rule,balance=kind,
                     baseline=half,nomination='k36_ensemble')
            bins.append(d.loc[keep,['id','block']].assign(**key,high=w[keep,0],low=w[keep,1]))
            # In the library match the other arms are forced to have a zero
            # difference. Report the diagnostics, never test those zeros.
            outcomes=selected if kind=='summary' else {k:selected[k] for k in ['early','adult']}
            assess(d,outcomes,meta,fn,key,w,results,libraries)
        print(stage,half,{k:len(v) for k,v in digest.items()},'failed',len(failure),flush=True)
    r=pd.DataFrame(reports)
    f=pd.DataFrame(failure) if failure else pd.DataFrame(columns=['split','baseline','balance','reason'])
    out=pd.DataFrame(results)
    base='within_adjusted_'+stage+'_'
    for key,table in [('support',r),('failures',f),('effects',out),('samples',pd.concat(libraries,ignore_index=True)),
               ('imbalance',pd.concat(qrows,ignore_index=True)),('pairs',pd.concat(matched,ignore_index=True)),
               ('weights',pd.concat(bins,ignore_index=True)),('decomposition',pd.DataFrame(decomposed))]:
        if key=='decomposition' and table.empty:
            continue
        extension='.tsv.gz' if key in ['samples','imbalance','pairs','weights'] else '.tsv'
        write(table,TAB/(base+key+extension))
    print(r.groupby(['baseline','balance'])[['ess','training','validation','count_imbalance']].mean().round(5).to_string())
    print(out.query("measure=='ratio'")[['baseline','balance','readout','estimate','low','high',
           'chr_low','chr_high']].round(4).to_string(index=False))


if __name__=='__main__':
    a=argparse.ArgumentParser()
    a.add_argument('stage',choices=RULES)
    run(a.parse_args().stage)

