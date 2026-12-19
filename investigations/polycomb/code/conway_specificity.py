# investigations/polycomb/code/conway_specificity.py
"""Challenge the mESC H3K36me2 transfer with reverse assignments and within-condition controls."""
import argparse
import warnings

import numpy as np
import pandas as pd
from scipy.stats import spearmanr

from conway_matrix import Panel,CONTRASTS,delete_bounds
from conway_contrasts import design,choose,statistic
from branches import BalanceFailure,PerfectSeparationWarning,weigh
from helpers import AUTO,TAB,read,write


def contrast_scores(panel,name):
    a,b=CONTRASTS[name]
    first=panel.terms(a,'di')[1]
    second=panel.terms(b,'di')[1]
    assert first.shape==second.shape==(len(panel.d),2)
    # Use the exact ratio calculation for the ranking in both pairings.
    # The difference of logs agrees to roundoff, but with discrete counts
    # floating-point ties at a quartile may otherwise split by formula.
    primary=panel.change(name,'di')
    a_raw=panel.counts(a,'di','cpm',.5)
    b_raw=panel.counts(b,'di','cpm',.5)
    exchanged=np.log2(b_raw[:,::-1]/a_raw)
    np.testing.assert_allclose(primary,second-first,atol=1.e-8)
    np.testing.assert_allclose(exchanged,second[:,::-1]-first,atol=1.e-8)
    np.testing.assert_allclose(primary.mean(axis=1),exchanged.mean(axis=1),atol=1.e-8)
    out={'actual':primary,'exchange':exchanged}
    for key,x,y in [('baseline_replicates',a_raw,b_raw),('perturbed_replicates',b_raw,a_raw)]:
        out[key]=np.log2(np.column_stack([x[:,1]/x[:,0],y[:,1]/y[:,0]]))
    return out


def design_matrix(p,assignment,test):
    z=design(p,'local',0)
    if test=='omit_reference':
        assert 'wt_tri_0' in z
        z=z[[k for k in z if not k.startswith('wt_tri_')]]
    if test=='both_ub':
        for cell in CONTRASTS['rescue']:
            raw,logged=p.terms(cell,'ub')
            for j in range(raw.shape[1]):
                z[f'{cell}_ub_{j}']=raw[:,j]
                z[f'{cell}_ub_{j}_log']=logged[:,j]
    if test=='pooled':
        first,second=CONTRASTS[assignment]
        for label in ['cpm','log']:
            i=0 if label=='cpm' else 1
            values=np.column_stack([p.terms(a,'di')[i] for a in [first,second]])
            z['pooled_di_'+label]=values.mean(axis=1)
            z['pooled_di_'+label+'_sq']=values.mean(axis=1)**2
    assert z.columns.is_unique and np.isfinite(z.to_numpy()).all()
    return z


def split(mask,score,check,x):
    v=np.flatnonzero(mask)
    if len(v)<80:
        raise BalanceFailure('Fewer than 80 eligible windows')
    a,b=np.quantile(score[v],[.25,.75])
    if b<=a:
        raise BalanceFailure('Inseparable thresholds')
    upper=mask&(score>=b)
    lower=mask&(score<=a)
    select=upper|lower
    with warnings.catch_warnings():
        warnings.simplefilter('error',PerfectSeparationWarning)
        h,l,diagnostics=weigh(upper[select],x[select].reset_index(drop=True))
    if min(1./(h@h),1./(l@l))<20:
        raise BalanceFailure('Fewer than 20 effective windows')
    w=np.zeros((len(mask),2))
    w[select]=np.column_stack([h,l])
    stats=dict(total=len(v),n_upper=upper.sum(),n_lower=lower.sum(),
          lower_threshold=a,upper_threshold=b,ess_high=1./(h@h),ess_low=1./(l@l),
          smd=diagnostics.weighted_smd.abs().max(),selected=(h-l)@score[select],
          checked=(h-l)@check[select],correlation=spearmanr(score[v],check[v]).statistic,
          n_held_above0_upper=(check[upper]>0).sum(),n_held_above0_lower=(check[lower]>0).sum())
    return w,stats


def profiles(panel,mask,region,reference):
    support=[];exclusions=[];saved=[];all_arms={}
    for assignment in ['EV']+(['rescue'] if panel.phase!='first' else []):
        all_scores=contrast_scores(panel,assignment)
        plans=['local','pooled','omit_reference']
        if panel.phase!='first':
            plans.append('both_ub')
        for control in plans:
            x=design_matrix(panel,assignment,control)
            for kind,values in all_scores.items():
                if control in ['pooled','omit_reference'] and kind!='actual':
                    continue
                n=2 if kind in ['actual','exchange'] else 1
                keys=dict(region=region,profile=assignment,assignment=kind,match=control)
                stack=[]
                for j in range(n):
                    label=dict(**keys,choice=j+1)
                    try:
                        w,stat=split(mask,values[:,j],values[:,1-j],x)
                    except (BalanceFailure,PerfectSeparationWarning) as error:
                        exclusions.append(dict(**label,reason=str(error)))
                        continue
                    stack.append(w)
                    support.append(dict(**label,reuse=control=='pooled',**stat))
                    if assignment=='EV' and region=='active_upper' and kind=='actual' and control=='local':
                        recorded=reference[(reference.selection==region)&(reference.model=='local')&(reference.split==j+1)]
                        ix=np.flatnonzero(w.sum(axis=1)>0.)
                        np.testing.assert_array_equal(ix,recorded.row)
                        np.testing.assert_allclose(w[ix],recorded[['high','low']].to_numpy(),atol=1.e-8)
                if len(stack)==n:
                    w=np.mean(stack,axis=0)
                    ix=np.flatnonzero(w.sum(axis=1)>0.)
                    kept=panel.d.iloc[ix][['chrom','start','end','row']].copy()
                    saved.append(kept.assign(**keys,high=w[ix,0],low=w[ix,1]))
                    all_arms[assignment,kind,control]=w
        print('Assigned',region,assignment,'fits',len(support),'unsupported',len(exclusions),flush=True)
    return all_arms,support,exclusions,saved


def measured(panel,w,labels):
    # Compute the same contrast at every perturbation without changing
    # the genomic weights. Uniform scale cancels from log ratios.
    output={};libraries=[]
    for name,signal,ratio in [('ratio',panel.raw,True),('meanlog',panel.log,False)]:
        score,deleted,high,low=statistic(signal,w,labels,log_ratio=ratio)
        assert np.isfinite(score).all() and np.isfinite(deleted).all()
        for j,s in panel.meta.iterrows():
            libraries.append(dict(summary=name,gsm=s.gsm,cell=s.cell,rep=s.rep,assay=s.mark,
                                  upper=high[j],lower=low[j],score=score[j]))
        for mark in ['ub','tri','di','input','ac']:
            profile={}
            for k,(a,b) in CONTRASTS.items():
                if not (panel.available(a,mark) and panel.available(b,mark)):
                    continue
                first=panel.names(a,mark).index.to_numpy()
                second=panel.names(b,mark).index.to_numpy()
                assert len(first)==len(second)
                differences=score[second]-score[first]
                dropped=deleted[:,second]-deleted[:,first]
                profile[k]=(differences.mean(),dropped.mean(axis=1))
                if len(first)>1:
                    for i in range(len(first)):
                        profile[f'{k}_{i+1}']=(differences[i],dropped[:,i])
            def combine(label,a,b,c1,c2):
                if a in profile and b in profile:
                    profile[label]=tuple(c1*x+c2*y for x,y in zip(profile[a],profile[b],strict=True))
            combine('E14','clone1','clone2',.5,.5)
            combine('AJ_minus_E14','AJ','E14',1.,-1.)
            combine('AJ_minus_EV','AJ','EV',1.,-1.)
            combine('PCL_minus_TCF','PCL','TCF',1.,-1.)
            combine('AJ_vs_PCL','AJ_minus_E14','PCL_minus_TCF',1.,-1.)
            combine('rescue_minus_EV','rescue','EV',1.,-1.)
            for label,(value,omission) in profile.items():
                output[name,mark,label]=(value,omission)
    return output,libraries


def save_effects(known,stamp,ref=None,reference=None):
    result=[]
    for (summary,assay,target),(center,omitted) in known.items():
        if reference is not None:
            other,drop=reference[summary,assay,target]
            center-=other
            omitted=omitted-drop
        lo,hi=delete_bounds(center,omitted)
        result.append(dict(**stamp,summary=summary,assay=assay,outcome=target,reference=ref or 'none',
                           estimate=center,low=lo,high=hi,min_delete=omitted.min(),max_delete=omitted.max()))
    return result


def run(phase):
    p=Panel(phase,50)
    records=read(TAB/f'conway_{phase}_50_all_sites.tsv.gz')
    old=read(TAB/f'conway_{phase}_50_all_effects.tsv.gz')
    previous=old[(old.population=='all')&(old.model=='local')&(old['summary']!='rx_difference')]
    labels=pd.Index(AUTO).get_indexer(p.d.chrom)
    assert set(labels)==set(range(19))
    choices=choose(p)
    all_results=[];assignments=[];excluded=[];windows=[];per_sample=[]
    for area in ['active_upper','active_all','intergenic_upper']:
        use=np.asarray(choices[area],dtype=bool)
        arm,diag,fail,retained=profiles(p,use,area,records)
        assignments.extend(diag);excluded.extend(fail);windows.extend(retained)
        fits={}
        for key,w in arm.items():
            assignment,kind,control=key
            stamp=dict(region=area,profile=assignment,assignment=kind,match=control)
            try:
                results,values=measured(p,w,labels)
            except BalanceFailure as why:
                excluded.append(dict(**stamp,choice='measurement',reason=str(why)))
                continue
            fits[key]=results
            per_sample.extend([{**stamp,**row} for row in values])
            all_results.extend(save_effects(results,stamp))
            if key==('EV','actual','local'):
                check=previous[previous.selection==area]
                assert len(check)==len(results),(area,len(check),len(results))
                for r in check.itertuples(index=False):
                    q=results[r.summary,r.mark,r.contrast]
                    np.testing.assert_allclose(q[0],r.estimate,atol=1.e-8)
                    np.testing.assert_allclose(delete_bounds(*q),[r.chr_low,r.chr_high],atol=1.e-8)
        for key,results in fits.items():
            assignment,kind,control=key
            stamp=dict(region=area,profile=assignment,assignment=kind,match=control)
            if kind!='actual':
                base=(assignment,'actual',control)
                if base in fits:
                    all_results.extend(save_effects(results,stamp,'actual',fits[base]))
            if control!='local':
                base=(assignment,kind,'local')
                if base in fits:
                    all_results.extend(save_effects(results,stamp,'local',fits[base]))
            if assignment=='rescue' and kind=='actual':
                base=('EV',kind,control)
                if base in fits:
                    all_results.extend(save_effects(results,stamp,'EV',fits[base]))
        print('Assessed',area,len(fits),'complete specifications',flush=True)
    prefix='conway_challenges_'+phase+'_'
    effects=pd.DataFrame(all_results)
    missed=pd.DataFrame(excluded) if excluded else pd.DataFrame(columns=['region','assignment','match','choice','reason'])
    for key,x in [('effects.tsv',effects),('assignments.tsv',pd.DataFrame(assignments)),
                   ('windows.tsv.gz',pd.concat(windows,ignore_index=True)),('samples.tsv.gz',pd.DataFrame(per_sample)),
                   ('unsupported.tsv',missed)]:
        write(x,TAB/(prefix+key))
    view=effects[(effects.region=='active_upper')&(effects['summary']=='ratio')&
                 (effects.assay=='tri')&(effects.reference=='none')]
    print(view.pivot(index=['profile','assignment','match'],columns='outcome',values='estimate').round(3).to_string())


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('phase',choices=['first','rescue','all'])
    run(p.parse_args().phase)
