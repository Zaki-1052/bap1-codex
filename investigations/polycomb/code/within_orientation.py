# investigations/polycomb/code/within_orientation.py
"""Test local H3K36me2 changes between segments of a single long gene.

The H3K36me2 splits separate assignment, control balancing and validation.
Locus weights averaged across these splits are used once per outcome library.
"""
import argparse
import warnings

import numpy as np
import pandas as pd

from branches import weigh,BalanceFailure,PerfectSeparationWarning
from helpers import TAB,read,write
from k36_six import pairs as partitions
from me1_within import (HALVES,OPPOSITE,WIDTH,MODES,assess,delta,
                       inputs,pairs as by_me1)
from side_evidence import chromosome_draws


def nominate(d,logs,subset,driver):
    if driver=='me1':
        for which in HALVES:
            h,l,t1,t2=by_me1(d,subset,which)
            yield dict(split=which,selected=which,control='none',checked=OPPOSITE[which],
                  tie_high=t1,tie_low=t2),h,l,d['me1_effect_'+which].to_numpy(),None,d['me1_effect_'+OPPOSITE[which]].to_numpy()
        return
    x=logs['k36']
    assert x.shape[1]==12
    supported=d.expressed.copy()
    if subset=='internal':
        supported &= d.internal
    else:
        assert subset=='all'
    first=x[:,:6]
    change=x[:,6:]-first
    keep=d[supported].index
    z=d.loc[keep,'id']
    for i,(assign,baseline,validate) in enumerate(partitions('balanced')):
        assert len(set(np.r_[assign,baseline,validate]))==6
        picked=change[:,assign].mean(axis=1)
        v=pd.Series(picked[keep].round(10),index=keep)
        groups=v.groupby(z,sort=False)
        h=groups.idxmax().to_numpy();l=groups.idxmin().to_numpy()
        ok=h!=l
        h=h[ok];l=l[ok]
        assert d.id.iloc[h].is_unique and (picked[h]>picked[l]).all()
        np.testing.assert_array_equal(d.id.to_numpy()[h],d.id.to_numpy()[l])
        count=lambda k: (v.eq(groups.transform(k)).groupby(z,sort=False).sum().to_numpy()[ok]>1).sum()
        identify=lambda k: ','.join(map(str,k+1))
        key=dict(split=str(i),selected=identify(assign),control=identify(baseline),
                 checked=identify(validate),tie_high=count('max'),tie_low=count('min'))
        yield key,h,l,picked,first[:,baseline].mean(axis=1),change[:,validate].mean(axis=1)


def schemes(stage,driver,mode):
    if driver=='k36':
        yield 'raw','none',[]
        yield 'sequence','none',[]
    alt='me1' if driver=='k36' else 'k36'
    adjustments=[('baseline',[]),('ac',['ac']),(alt,[alt]),('both',['ac',alt])]
    if stage in ['ub','all']:
        adjustments.extend([('ub',['ub']),('activity',['ac','ub']),('combined',['ac',alt,'ub'])])
    if stage in ['normal','all']:
        adjustments.append(('development',['normal']))
    if stage=='all':
        adjustments.append(('complete',['ac',alt,'ub','normal']))
    for baseline in HALVES:
        for name,extra in adjustments:
            if mode=='unique' and name not in ['baseline','both','combined']:
                continue
            if driver=='me1' and name=='baseline':
                continue
            yield name,baseline,extra


def features(d,ctrl,rule,half,markers,stage):
    # d stores log means for raw counts using a half-read offset and for K36
    # plotting tracks using 1 added to the normalized regional mean.
    fields=['midpoint','GC','CG','hidden','unresolved','bp','first','last']
    if half in HALVES:
        fields+=['early_ctrl_'+half,'adult_ctrl_'+half]
    for k in markers:
        fields += [k+'_ctrl',k+'_effect']
    u=d[fields].astype(float).copy()
    if ctrl is not None:
        u['held_control']=ctrl
    for k in list(u.columns):
        if k not in ['first','last','unresolved','bp']:
            u[k+'_sq']=u[k]**2
    if rule=='raw':
        u=u[[]]
    assert np.isfinite(u.to_numpy()).all()
    return u


def balanced(d,h,l,x):
    # Condition the signed high-minus-low difference on where the K36 high
    # block lies relative to the 5' end. Overlap weights on this sign give zero
    # weighted high-minus-low difference for each included variable.
    orientation=h<l
    if x.shape[1]==0:
        w=np.ones(len(h))/len(h)
        maximum=0.
    else:
        x0=x.to_numpy()
        difference=x0[h]-x0[l]
        signed=np.where(orientation[:,None],difference,-difference)
        with warnings.catch_warnings():
            warnings.simplefilter('error',PerfectSeparationWarning)
            a,b,diagnostics=weigh(orientation,pd.DataFrame(signed,columns=x.columns))
        w=(a+b)/2.
        maximum=diagnostics.weighted_smd.abs().max()
        np.testing.assert_allclose(w@orientation,.5,atol=1.e-8)
        assert np.max(np.abs((w@difference)/(signed.std(axis=0)+1.e-8)))<1.e-5
    ess=1./(w@w)
    if ess<100:
        raise BalanceFailure('effective sample size below 100 genes')
    full=np.zeros((len(d),2))
    full[h,0]=w
    full[l,1]=w
    np.testing.assert_allclose(full.sum(axis=0),[1.,1.])
    assert not np.any(full[:,0]*full[:,1])
    return full,dict(n=len(h),n_nearer=orientation.sum(),mass_nearer=w@orientation,ess=ess,
                     max_weight=w.max(),smd=maximum,
                     mean_separation=w@np.abs(d.ordinal.to_numpy()[h]-d.ordinal.to_numpy()[l])*WIDTH)


def subset_weights(d,subset,driver,stage,mode,x):
    support=[];bad=[];keep=[];workspace={}
    for key,h,l,assignment,ctrl,verification in nominate(d,x,subset,driver):
        lfc={f:d[f].to_numpy() for f in ['me1_effect','early_effect','adult_effect','k36_effect','ac_effect',
            'ub_effect','normal_effect','midpoint','hidden'] if f in d}
        fields=dict(assigned=assignment,validation=verification,**lfc)
        z=pd.DataFrame(fields)
        local=z.to_numpy()[h]-z.to_numpy()[l]
        for label,baseline,more in schemes(stage,driver,mode):
            tag=dict(mode=mode,area=subset,driver=driver,match=label,baseline=baseline,**key)
            u=features(d,ctrl,label,baseline,more,stage)
            try:
                w,info=balanced(d,h,l,u)
            except (BalanceFailure,PerfectSeparationWarning) as exc:
                bad.append({**tag,'reason':str(exc)})
                continue
            observed=w[h,0]@local
            info['held_greater']=int((local[:,1]>0).sum())
            info['held_equal']=int((local[:,1]==0).sum())
            info['held_rate']=w[h,0]@(local[:,1]>0)
            info['adult_lower']=int((local[:,4]<0).sum())
            info['adult_lower_rate']=w[h,0]@(local[:,4]<0)
            assert list(z.columns)[4]=='adult_effect'
            info.update(dict(zip(z.columns,observed,strict=True)))
            assert info['assigned']>0
            support.append({**tag,**info})
            workspace.setdefault((label,baseline),[]).append(w)
            if mode=='map30' and driver=='k36' and subset=='internal' and label in ['sequence','complete']:
                keep.append(pd.DataFrame(dict(id=d.id.to_numpy()[h],high=d.block.to_numpy()[h],low=d.block.to_numpy()[l],
                           weight=w[h,0],selected_gap=local[:,0],held_gap=local[:,1])).assign(**tag))
    return support,bad,keep,workspace



def verify_previous(d,stage,tag,weights):
    # The joint adjustment on an me1 nomination was already run in me1_within.
    # The two independent weighting implementations should coincide.
    reference=read(TAB/f'me1_within_{stage}_weights.tsv.gz')
    q=reference[(reference['mode']=='map30')&(reference.area==tag['area'])&(reference.match=='chromatin')&
                (reference.baseline==tag['baseline'])]
    assert set(q.nomination)==set(HALVES)
    x=np.zeros_like(weights)
    index=pd.Index(d.block)
    for field,j in [('high',0),('low',1)]:
        ids=index.get_indexer(q[field])
        assert ids.min()>=0
        np.add.at(x[:,j],ids,.5*q.weight.to_numpy())
    np.testing.assert_allclose(x,weights,atol=1.e-8)


def run(stage):
    details=[];missing=[];pairs=[];samples=[];rows=[];aggregate=[]
    for mode in MODES:
        d,y,meta,x,_=inputs(mode,stage)
        d['first']=d.ordinal.eq(1)
        d['last']=d.ordinal.eq(d.n_full)
        fn=chromosome_draws(d.chrom.to_numpy())
        for area in ['internal','all']:
            if mode=='unique' and area=='all':
                continue
            for driver in ['me1','k36']:
                meta0={k:v for k,v in meta.items() if k!=driver}
                data={k:v for k,v in y.items() if k!=driver}
                info,bad,part,weights=subset_weights(d,area,driver,stage,mode,x)
                details.extend(info);missing.extend(bad);pairs.extend(part)
                expected=36 if driver=='k36' else 2
                for (match,baseline),w in weights.items():
                    key=dict(mode=mode,area=area,driver=driver,match=match,baseline=baseline,
                             nomination='mean' if driver=='me1' else 'k36_ensemble')
                    if len(w)!=expected:
                        print('skipped incomplete assignment',key,len(w),expected,flush=True)
                        continue
                    average=np.mean(w,axis=0)
                    np.testing.assert_allclose(average.sum(axis=0),1.)
                    # Require equal weights on each gene after averaging all splits.
                    tab=pd.DataFrame(dict(id=d.id,high=average[:,0],low=average[:,1]))
                    by=tab.groupby('id')[['high','low']].sum()
                    np.testing.assert_allclose(by.high,by.low,atol=1.e-9)
                    if mode=='map30' and driver=='me1' and match=='both':
                        verify_previous(d,stage,key,average)
                    if mode=='map30':
                        active=average.sum(axis=1)>0
                        aggregate.append(tab.loc[active].assign(**key,block=d.loc[active,'block']))
                    assess(d,data,meta0,fn,key,average,rows,samples)
                print(stage,mode,driver,area,'support',len(info),'missing',len(bad),'estimates',len(rows),flush=True)
    out=pd.DataFrame(rows)
    assert out.loc[out.driver.eq('k36'),'readout'].eq('me1').any()
    assert (out.driver!=out.readout).all()
    support=pd.DataFrame(details)
    stat=support.groupby(['mode','area','driver','match','baseline']).agg(supported=('split','size'),min_ess=('ess','min'),
              n_genes=('n','min'),maximum_smd=('smd','max'),assignment=('assigned','mean'),held=('validation','mean'),
              held_min=('validation','min'),held_max=('validation','max'),held_rate=('held_rate','mean'),
              gap=('mean_separation','mean'),adult_lower_rate=('adult_lower_rate','mean')).reset_index()
    log=pd.DataFrame(missing)
    if log.empty:
        log=pd.DataFrame(columns=['mode','area','driver','match','baseline','split','reason'])
    for label,frame in [('support',support),('summary',stat),('failures',log),('pairs',pd.concat(pairs,ignore_index=True)),
                 ('weights',pd.concat(aggregate,ignore_index=True)),('effects',out),('samples',pd.concat(samples,ignore_index=True))]:
        extension='.tsv.gz' if label in ['samples','weights','pairs','support'] else '.tsv'
        write(frame,TAB/('within_orientation_'+stage+'_'+label+extension))
    print(stat.query("mode=='map30' and area=='internal'").round(4).to_string(index=False))
    print(out.query("mode=='map30' and measure=='ratio' and area=='internal' and readout in ['adult','adult_minus_early']")[
              ['driver','match','baseline','readout','estimate','low','high','chr_low','chr_high']].round(4).to_string(index=False))


if __name__=='__main__':
    a=argparse.ArgumentParser()
    a.add_argument('stage',choices=['initial','ub','normal','all'])
    run(a.parse_args().stage)

