# investigations/polycomb/code/substrate.py
"""Check continuous and thresholded H3K27me3 responses conditional on measured H3K27me1.

The published source of the high/low comparison changes by analysis.
Use exactly the weights saved by me1_forecast or me1_condition except
for an explicit extension that also balances reference visibility.
"""
import argparse
import warnings

import numpy as np
import pandas as pd

from branches import weigh,BalanceFailure,PerfectSeparationWarning
from condition_counts import coverage
from helpers import TAB,read,write
from me1_forecast import load_panel,design,panels,signals,values
from me1_within import HALVES,OPPOSITE,interaction
from methyl_readouts import data
from side_evidence import chromosome_draws,population_contrast
from within_mask import summarize


def prior(d,label):
    out={}
    weights=read(TAB/f'me1_{label}_weights.tsv.gz')
    direct=read(TAB/f'me1_{label}_effects.tsv')
    for (score,match),q in weights[weights['mode'].eq('map30')].groupby(['score','match']):
        ref=direct[(direct.score==score)&(direct['match']==match)&(direct['mode']=='map30')]
        assert set(ref.statistic)=={'ratio','meanlog'}
        assert q.landmark.tolist()==d.landmark.tolist()
        o=q[['high','low']].to_numpy()
        np.testing.assert_allclose(o.sum(axis=0),1.)
        out['H3K27me1',score,match]=(o,ref)
    weights=read(TAB/f'conditional_me1_{label}_weights.tsv.gz')
    direct=read(TAB/f'conditional_me1_{label}_effects.tsv')
    for tag,q in weights.groupby('tag'):
        split,match=tag.split('_')
        ref=direct[(direct.selection==split)&(direct['match']==match)]
        assert set(ref.statistic)=={'ratio','meanlog'}
        assert q.landmark.tolist()==d.landmark.tolist()
        o=q[['high','low']].to_numpy()
        np.testing.assert_allclose(o.sum(axis=0),1.)
        out['H3K36me2',split,match]=(o,ref)
    return out


def masks(d,label,roster):
    _,_,y=signals(d,label,'map30')
    raw={};support=[];miss=[];weights=[]
    for number,score,assign,check in values(y,label):
        a,b=np.quantile(assign,[.25,.75])
        assert b>a
        use=(assign<=a)|(assign>=b)
        high=(assign[use]>=b)
        q=d[use].reset_index(drop=True)
        for scheme in ['local','joint']:
            x=design(q,scheme)
            key=('H3K27me1',score,scheme)
            hh=q.hidden
            for additional in [False,True]:
                name=scheme+'_visible' if additional else scheme
                stamp=dict(score=score,split=number,match=name,total=len(q),n_upper=high.sum(),n_lower=(~high).sum())
                if additional:
                    x=x.assign(hidden=hh,hidden_sq=hh**2)
                try:
                    with warnings.catch_warnings():
                        warnings.simplefilter('error',PerfectSeparationWarning)
                        h,l,bal=weigh(high,x)
                except (BalanceFailure,PerfectSeparationWarning) as err:
                    miss.append(dict(**stamp,why=str(err)))
                    continue
                o=np.zeros((len(d),2))
                o[use]=np.column_stack([h,l])
                raw.setdefault(('H3K27me1',score,name),[]).append(o)
                contrast=o[:,0]-o[:,1]
                support.append(dict(**stamp,upper_ess=1./(h@h),lower_ess=1./(l@l),max_smd=bal.weighted_smd.abs().max(),
                               chosen=contrast@assign,validation=contrast@check,hidden=(h-l)@hh.to_numpy(),
                               hidden_second=(h-l)@(hh.to_numpy()**2)))
    for key,solutions in raw.items():
        if len(solutions)!=2:
            print('Omitting incomplete fit',key,'retained',len(solutions),flush=True)
            continue
        combined=np.mean(solutions,axis=0)
        if key[2].endswith('_visible'):
            assert key not in roster
            roster[key]=(combined,None)
            weights.append(pd.DataFrame(dict(landmark=d.landmark,high=combined[:,0],low=combined[:,1],
                                             score=key[1],match=key[2])))
        else:
            np.testing.assert_allclose(combined,roster[key][0],atol=1.e-9)
    out=pd.DataFrame(support)
    errors=pd.DataFrame(miss) if miss else pd.DataFrame(columns=['score','split','match','why'])
    write(out,TAB/f'substrate_{label}_balance.tsv')
    write(errors,TAB/f'substrate_{label}_failures.tsv')
    if weights:
        write(pd.concat(weights,ignore_index=True),TAB/f'substrate_{label}_weights.tsv.gz')
    print('Recalculated original local and joint assignments',label,'fits',len(out),'failed',len(miss),flush=True)


def attribution(y,w):
    # Preserve undefined uncertainty when an arm has no observed events.
    p=w.T@y
    present=(w>0)
    x=w*y[:,None]
    counts=x.sum(axis=0)
    np.testing.assert_allclose(p,counts,atol=1.e-10)
    z=np.divide(x,p[None,:],out=np.zeros_like(x),where=p[None,:]>0)
    r=np.divide(1.,(z**2).sum(axis=0),out=np.zeros(2),where=p>0)
    # Delete one position at a time without refitting the design.
    dropped=(p[None,:]-x)/(1-w)
    assert np.min(dropped)>-1.e-8 and np.max(dropped)<1.+1.e-8
    diff=dropped[:,0]-dropped[:,1]
    values={}
    for j,name in enumerate(['high','low']):
        values.update({name+'_all':int(present[:,j].sum()),name+'_events':int(present[:,j]@y),
                       name+'_ess':1./(w[:,j]@w[:,j]),name+'_event_ess':r[j],
                       name+'_fraction':p[j],name+'_max_event_fraction':z[:,j].max() if p[j]>0 else np.nan})
    values.update(diff=p[0]-p[1],min_without=diff.min(),max_without=diff.max(),
                  ratio=p[0]/p[1] if p[1]>0 else np.nan)
    return values,z,diff


def frequencies(d,w,event,stamp,draw):
    obs,z,loo=attribution(event,w)
    boots=draw(w*event[:,None])/draw(w)
    diff=boots[:,0]-boots[:,1]
    lo,hi=np.quantile(diff,[.025,.975])
    both=(boots>0).all(axis=1)
    # Intervals for the ratio are only shown where each bootstrapped
    # denominator and numerator was strictly positive in >=97.5% of draws.
    reported=both.mean()>=.975
    if reported:
        lower,upper=np.quantile(boots[both,0]/boots[both,1],[.025,.975])
    else:
        lower=upper=np.nan
    key=dict(**stamp,**obs,chr_diff_low=lo,chr_diff_high=hi,ratio_low=lower,ratio_high=upper,
             positive_draws=both.sum(),draws=len(both),
             high_chrom=d.loc[z[:,0]>0,'chrom'].nunique(),low_chrom=d.loc[z[:,1]>0,'chrom'].nunique())
    sites=d.loc[event.astype(bool),['landmark','chrom','center','hidden']].copy()
    idx=sites.index.to_numpy()
    sites=sites.assign(**stamp,high=w[idx,0],low=w[idx,1],fraction_high=z[idx,0],fraction_low=z[idx,1],
                       diff_without=loo[idx])
    return key,sites


def responses(w,measurements,draw,held=None):
    tables={}
    for name,mode,scale,y,s in measurements:
        if mode=='unique':
            continue
        if held and name=='adult':
            ix=HALVES[held]
            y=y[:,ix]
            s=s.iloc[ix].reset_index(drop=True)
        # The meanlog input from data() has already been transformed.
        statistic='ratio' if scale=='ratio' else 'difference'
        v,b=population_contrast(y,*w.T,draw,statistic=statistic)
        tables[name,scale]=(v,b,s)
    return tables


def estimates(stamp,measures,prev=None,subtract=None):
    rows=[];samples=[];stages={}
    for (name,scale),(x,b,s) in measures.items():
        if subtract is not None:
            u,v,m=subtract[name,scale]
            assert m.key.equals(s.key)
            x=x-u;b=b-v
        fit=summarize(x,b,s)
        if prev is not None and name in ['adult','early','rna_25kb']:
            field='RNA_held' if name=='rna_25kb' else name
            ref=prev.loc[prev.statistic.eq(scale),field].item()
            np.testing.assert_allclose(fit[0]['estimate'],ref,atol=1.e-9)
        key=dict(**stamp,outcome=name,scale=scale)
        rows.append(dict(**key,**fit[0]))
        samples.append(pd.DataFrame(dict(sample=s.key,collection=s.collection,condition=s.condition,
                         sex=s.sex,contrast=x)).assign(**key))
        stages[name,scale]=fit
    for scale in ['ratio','meanlog']:
        value=interaction(stages['early',scale],stages['adult',scale])
        if prev is not None:
            ref=prev.loc[prev.statistic.eq(scale),'interaction'].item()
            np.testing.assert_allclose(ref,value['estimate'],atol=1.e-9)
        rows.append(dict(**stamp,outcome='adult_minus_early',scale=scale,**value))
    return rows,samples


def run(label):
    d=load_panel()
    d['hidden']=coverage(d,'summit','center',read(TAB/'mask_units.tsv.gz'))
    a=read(TAB/'raw_adult_site_map30.tsv.gz').set_index('landmark').loc[d.landmark].reset_index()
    assert len(d)==4752 and a.new_site.sum()==54 and d.landmark.is_unique
    np.testing.assert_array_equal(a.new_site,d.relative_new)
    panel=list(data(d))
    draw=chromosome_draws(d.chrom.to_numpy())
    groups=prior(d,label)
    masks(d,label,groups)
    fits={};effects=[];libraries=[];events=[];details=[]
    for (marker,score,match),(w,prev) in groups.items():
        stamp=dict(marker=marker,assignment=score,match=match)
        held=OPPOSITE[match[-1]] if match.startswith('adult_') else None
        r=responses(w,panel,draw,held)
        fits[marker,score,match]=r
        rows,samples=estimates({**stamp,'reference':'none'},r,prev)
        effects.extend(rows);libraries.extend(samples)
        for field in ['gain','loss','new_site','above','uncertain','untested']:
            event=a[field].to_numpy(dtype='f8')
            assert np.isin(event,[0.,1.]).all()
            item,sites=frequencies(d,w,event,dict(**stamp,event=field),draw)
            events.append(item)
            if field=='new_site':
                details.append(sites)
                if prev is not None:
                    np.testing.assert_allclose([item['high_fraction'],item['low_fraction']],
                           prev[['weighted_new_upper','weighted_new_lower']].values[0])
    for (marker,score,match),figures in fits.items():
        if match.startswith('adult_'):
            continue
        if marker=='H3K36me2':
            reference='original'
        elif match.endswith('_visible'):
            reference=match.replace('_visible','')
        else:
            reference='raw'
        if match==reference:
            continue
        stamp=dict(marker=marker,assignment=score,match=match,reference=reference)
        rows,samples=estimates(stamp,figures,subtract=fits[marker,score,reference])
        effects.extend(rows);libraries.extend(samples)
    t=pd.DataFrame(effects)
    write(t,TAB/f'substrate_{label}_effects.tsv')
    write(pd.concat(libraries,ignore_index=True),TAB/f'substrate_{label}_samples.tsv.gz')
    write(pd.DataFrame(events),TAB/f'substrate_{label}_events.tsv')
    write(pd.concat(details,ignore_index=True),TAB/f'substrate_{label}_new_peaks.tsv.gz')
    print(t.query("reference=='none' and outcome=='adult' and scale=='ratio'")[
        ['marker','assignment','match','estimate','low','high','chr_low','chr_high']].round(4).to_string(index=False))


if __name__=='__main__':
    a=argparse.ArgumentParser()
    a.add_argument('source',choices=['me1','normal'])
    run(a.parse_args().source)
