# investigations/polycomb/code/k36_metrics.py
"""Assess how the age and position effects depend on the H3K36me2 scale.

Repeat the same location comparison with three transformations of the
exposure libraries. Percentiles use each library's own distribution. A
log without offset requires positive values in all libraries being compared.
"""
import argparse
import warnings

import numpy as np
import pandas as pd
from scipy.stats import rankdata

from age_scores import design_for,setup
from branches import BalanceFailure,PerfectSeparationWarning,weigh
from helpers import TAB,read,write,fetch
from k36_six import assay_panels,pairs
from me1_forecast import signals
from me1_within import interaction
from methyl_groups import preparation,tag
from side_evidence import chromosome_draws,fixed_weights
from side_inference import signals as flank_signals
from side_response import K36_ALL,REGIONS,prepare,matched,assign
from substrate import frequencies
from within_mask import summarize


def transformed(x):
    assert x.shape[-2:]==(2,6) and x.min()>=0 and np.isfinite(x).all()
    # The two sides of a locus always share a single ranking scale.
    y=x.reshape(-1,12)
    rank=(rankdata(y,axis=0)-.5)/len(y)
    f=2.**np.linspace(-1.,1.,12)
    np.testing.assert_array_equal(rank,(rankdata(y*f,axis=0)-.5)/len(y))
    versions={'usual':np.log2(1.+x),'rank':rank.reshape(x.shape)}
    if x.min()>0:
        z=np.log2(y)
        np.testing.assert_allclose((np.log2(y*f)-z).std(axis=0),0.,atol=1.e-9)
        versions['pure_log']=z.reshape(x.shape)
    return versions


def controls(x):
    # Per-condition score on two sides is right minus left.
    return x if x.ndim==3 else x[:,1]-x[:,0]


def evidence(m,selected,base,checked,rank):
    first=m[:,0]
    response=m[:,1]-first
    a=response[:,selected].mean(axis=1)
    z=response[:,checked].mean(axis=1)
    if rank:
        a=a.round(12)
        z=z.round(12)
    return a,first[:,base].mean(axis=1),z


def nominate_sites(d,score,baseline,tri):
    t=d.copy()
    t['k36_baseline']=baseline
    t['tri_baseline']=tri
    a,b=np.quantile(score,[.25,.75])
    assert b>a
    tail=(score<=a)|(score>=b)
    high=score[tail]>=b
    with warnings.catch_warnings():
        warnings.simplefilter('error',PerfectSeparationWarning)
        h,l,stats=weigh(high,design_for(t[tail],'base'))
    w=np.zeros((len(d),2))
    w[tail]=np.column_stack([h,l])
    info=dict(n_upper=high.sum(),n_lower=(~high).sum(),ess_high=1./(h@h),ess_low=1./(l@l),
              lower=a,upper=b,max_smd=stats.weighted_smd.abs().max())
    return w,w[:,0]-w[:,1],info


def nominate_sides(d,region,index,score,baseline,check):
    v,report=assign(d,region,'k36me2',[(index,score,baseline,check)],'local')
    info=report[0]
    if v is None:
        raise BalanceFailure(info['reason'])
    signed=v[:,1]-v[:,0]
    np.testing.assert_allclose(signed@score,info['score'],atol=1.e-9)
    attrs=dict(n_right=info['right'],n_left=info['used']-info['right'],ess_right=info['ess_right'],
               ess_left=info['ess_left'],cut=info['cut'],max_smd=info['max_abs_smd'])
    return v,signed,attrs


def nomination(d,k,tri,region,cohort,keep):
    z=d[keep].reset_index(drop=True)
    transforms=transformed(k[keep])
    arrays={key:controls(v) for key,v in transforms.items()}
    for method,v in arrays.items():
        if cohort=='positive' and method=='rank':
            continue
        for control in ['usual'] if method=='usual' else [method,'usual']:
            stamp=dict(region=region,population=cohort,driver=method,baseline=control)
            valid=[];failed=[];weights=[]
            for i,(selected,base,hold) in enumerate(pairs('balanced')):
                desc=dict(**stamp,split=i,selected=tag(selected),control=tag(base),verified=tag(hold),
                          total=len(d),eligible=int(keep.sum()))
                assert len(set(np.r_[selected,base,hold]))==6
                all_scores={s:evidence(arr,selected,base,hold,s=='rank') for s,arr in arrays.items()}
                score,_,test=all_scores[method]
                ref=all_scores[control][1]
                try:
                    if region=='center':
                        c=tri[keep][:,0,base].mean(axis=1)
                        w,g,extra=nominate_sites(z,score,ref,c)
                    else:
                        w,g,extra=nominate_sides(z,region,i,score,ref,test)
                except (BalanceFailure,PerfectSeparationWarning) as err:
                    failed.append(dict(**desc,why=str(err)))
                    continue
                np.testing.assert_allclose(g@ref,0.,atol=1.e-7)
                extra.update(chosen_gap=g@score,check_gap=g@test,positive_mass=np.abs(g)@(g*test>0)/np.abs(g).sum())
                for label,(a,b,c) in all_scores.items():
                    extra['selected_'+label]=g@a
                    extra['control_'+label]=g@b
                    extra['held_'+label]=g@c
                valid.append(dict(**desc,**extra))
                m=np.zeros((len(d),2))
                m[keep]=w
                weights.append(m)
            assert len(valid)+len(failed)==36
            result=np.mean(weights,axis=0) if len(weights)==36 else None
            yield stamp,valid,failed,result


def locations(region,d):
    if region=='center':
        t=read(TAB/'timing_weights.tsv.gz')
        current=t[(t.population=='primary')&(t.rule=='base')].set_index('landmark')
        return current.loc[d.landmark,['upper','lower']].to_numpy()
    z=fixed_weights()['complete',region]
    assert z.index.isin(d.landmark).all()
    return z.reindex(d.landmark).fillna(0.).to_numpy()


def original(region):
    if region=='center':
        q=read(TAB/'timing_raw_libraries.tsv.gz')
        t=q[(q.population=='primary')&(q.rule=='base')&(q.region=='local')&(q['mode']=='map30')]
        return t.pivot(index='sample',columns='summary',values='contrast')
    q=read(TAB/'side_raw_samples.tsv.gz')
    t=q[(q.driver=='k36me2')&(q.region==region)&(q['where']==region)&(q.scope=='complete')&
        (q.frac==.25)&(q.model=='local')&(q['mode']=='map30')]
    f=t.set_index('sample',verify_integrity=True)[['ratio','meanlog','probability']].copy()
    f['ordering']=100.*f.pop('probability')
    return f


def observation(w,matrices,draw):
    if len(matrices)==1:
        y=matrices[0]
        a,b=w.T
        np.testing.assert_allclose(w.sum(axis=0),1.)
        light=np.log2(y+.25)
        report={}
        for scale,signal in [('ratio',y),('meanlog',light)]:
            arm=w.T@signal
            boot=np.stack([draw(v[:,None]*signal)/draw(v[:,None]) for v in [a,b]],axis=1)
            if scale=='ratio':
                assert min(arm.min(),boot.min())>0
                arm=np.log2(arm)
                boot=np.log2(boot)
            report[scale]=(arm[0]-arm[1],boot[:,0]-boot[:,1])
        return report
    assert len(matrices)==2
    np.testing.assert_allclose(w.sum(axis=0),.5)
    a,b=w.T
    left,right=matrices
    u,v=a[:,None],b[:,None]
    upper=u*left+v*right
    lower=v*left+u*right
    den=draw(u+v)
    meanlog=(u-v)*(np.log2(.25+left)-np.log2(.25+right))
    frac=np.divide(left,left+right,out=np.full_like(left,.5),where=(left+right)>0)
    order=(1.+np.sign(left-right))*.5
    share=100.*(u*frac+v*(1.-frac))
    ordering=100.*(u*order+v*(1.-order))
    assert min(upper.sum(axis=0).min(),lower.sum(axis=0).min())>0
    reports={'ratio':(np.log2(upper.sum(axis=0)/lower.sum(axis=0)),np.log2(draw(upper)/draw(lower)))}
    for name,score in [('meanlog',meanlog),('share',share),('ordering',ordering)]:
        reports[name]=(score.sum(axis=0),draw(score)/den)
    return reports


def evaluate(q,info,key,baseline=None):
    results=[];samples=[]
    for scale,(obs,draws) in q.items():
        if baseline is not None:
            obs=obs-baseline[scale][0]
            draws=draws-baseline[scale][1]
        assert obs.shape==(16,) and draws.shape[1]==16 and np.isfinite(draws).all()
        parts=[]
        for age,offset in [('early',0),('adult',8)]:
            s=info[age]
            v=obs[offset:offset+8]
            fit=summarize(v,draws[:,offset:offset+8],s)
            results.append(dict(**key,measure=scale,age=age,**fit[0]))
            samples.append(pd.DataFrame(dict(sample=s.key,collection=s.collection,sex=s.sex,
                    condition=s.condition,score=v)).assign(**key,measure=scale,age=age))
            parts.append(fit)
        results.append(dict(**key,measure=scale,age='adult_minus_early',**interaction(*parts)))
    return results,samples


def panel(group):
    if group=='center':
        d,_,k=preparation()
        d=setup(d,None)
        r=fetch('ub','local',columns=['row',*K36_ALL]).set_index('row').loc[d.row]
        raw=r[K36_ALL].to_numpy(dtype='f8').reshape(len(d),2,6)
        np.testing.assert_allclose(np.log2(raw+1.),k,atol=1.e-8)
        tri=assay_panels(d)['k36me3']
        info={};observed=[]
        for age in ['early','adult']:
            s,_,y=signals(d,age,'map30')
            info[age]=s;observed.append(y)
        yield 'center',d,raw,tri,info,[np.column_stack(observed)]
    else:
        d,_,k=prepare(matched('primary'))
        assert len(d)==4437
        info={age:read(TAB/f'coding_{age}_libraries.tsv') for age in ['early','adult']}
        mode,ids,measurements,pseudo=next(flank_signals('raw',d))
        assert mode=='map30' and pseudo==.25
        assert ids==info['early'].key.to_list()+info['adult'].key.to_list()
        for r in REGIONS:
            x=k[r].reshape(len(d),2,2,6)
            yield r,d,x,None,info,[measurements[r,side] for side in ['left','right']]


def run(group):
    details=[];failures=[];estimates=[];samples=[];values=[];events=[]
    for r,d,k,tri,s,measurements in panel(group):
        assert k.shape[0]==len(d) and np.min(k)>=0.
        expected=locations(r,d)
        ref=original(r)
        sample_ids=s['early'].key.tolist()+s['adult'].key.tolist()
        assert len(ref)==16 and set(ref.index)==set(sample_ids)
        fn=chromosome_draws(d.chrom.to_numpy())
        positive=k.reshape(len(d),-1).min(axis=1)>0
        panels={'all':np.ones(len(d),bool)}
        if not positive.all():
            panels['positive']=positive
        if group=='center':
            sites=read(TAB/'raw_adult_site_map30.tsv.gz').set_index('landmark').loc[d.landmark]
            assert sites.new_site.sum()==54
        all_results={}
        print('Population',r,len(d),'all-positive',positive.sum(),flush=True)
        for label,use in panels.items():
            for stamp,v,e,w in nomination(d,k,tri,r,label,use):
                details.extend(v);failures.extend(e)
                if w is None:
                    print('Unsupported',stamp,len(e),flush=True)
                    continue
                key=stamp['driver'];control=stamp['baseline']
                if label=='all' and key=='usual':
                    np.testing.assert_allclose(w,expected,atol=1.e-8)
                z=observation(w,measurements,fn)
                if label=='all' and key=='usual':
                    for x in ref.columns:
                        np.testing.assert_allclose(z[x][0],ref.loc[sample_ids,x],atol=1.e-8)
                field=['upper','lower'] if r=='center' else ['left','right']
                values.append(pd.DataFrame(w,columns=field).assign(**stamp,landmark=d.landmark,
                    all_positive=positive))
                if r=='center':
                    for outcome in ['gain','loss','new_site','untested','above','below','uncertain']:
                        event=sites[outcome].to_numpy(dtype='f8')
                        stats,_=frequencies(d,w,event,dict(**stamp,event=outcome),fn)
                        events.append(stats)
                all_results[label,key,control]=z
                comparisons={'none':None}
                if key!='usual':
                    comparisons['usual']=all_results[label,'usual','usual']
                if label!='all':
                    comparisons['whole_usual']=all_results['all','usual','usual']
                if key!=control:
                    comparisons['own_baseline']=all_results[label,key,key]
                for baseline,results in comparisons.items():
                    if results is not None and all(np.array_equal(z[x][0],results[x][0]) for x in z):
                        print('Identical library scores',stamp,baseline,flush=True)
                        continue
                    obs,libs=evaluate(z,s,dict(**stamp,subtract=baseline),results)
                    estimates.extend(obs);samples.extend(libs)
        print('Complete region',r,'failed assignments',len(failures),flush=True)
    prefix='k36_metrics_'+group+'_'
    t=pd.DataFrame(estimates)
    bad=pd.DataFrame(failures) if failures else pd.DataFrame(columns=['region','population','driver','baseline','split','why'])
    for file,tab in [('support.tsv.gz',pd.DataFrame(details)),('unsupported.tsv',bad),('effects.tsv',t),
                     ('samples.tsv.gz',pd.concat(samples,ignore_index=True)),('weights.tsv.gz',pd.concat(values,ignore_index=True))]:
        write(tab,TAB/(prefix+file))
    if events:
        write(pd.DataFrame(events),TAB/(prefix+'events.tsv'))
    show=t[(t['subtract'].eq('none'))&(t.driver==t.baseline)&(t.measure.isin(['share','ratio']))]
    print(show[['region','population','driver','measure','age','estimate','low','high','chr_low','chr_high']].round(4).to_string(index=False))


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('group',choices=['center','flanks'])
    run(p.parse_args().group)
