# investigations/polycomb/code/tri_within.py
"""Do disjoint K36me3 measurements follow or account for position-specific K36me2 associations?"""
import argparse
from collections import defaultdict

import numpy as np
import pandas as pd

from helpers import AUTO,TAB,read,write
from me1_within import inputs,HALVES,OPPOSITE,interaction
from side_contribution import chromosome_draws,fraction_ols
from side_evidence import population_contrast
from tri_positions import measurements
from within_influence import assignments,gene_terms
from within_mask import summarize
from within_orientation import nominate,features,balanced,BalanceFailure,PerfectSeparationWarning


def terms(stage):
    # The two unused K36 sample strata provide the control or response
    # for adjustment. A pooled response adjustment uses all samples.
    for amount in ['none','baseline','change','all_pairs']:
        yield 'sequence','none',[],amount,'intact'
    if stage=='initial':
        rule='both'
        base=['me1','ac']
    else:
        rule='complete'
        base=['me1','ac','ub','normal']
    for half in HALVES:
        for amount in ['none','baseline','change','all_pairs']:
            yield rule,half,base,amount,'intact'
        # The profile adjustment uses the same half of K27me3 measurements
        # as baseline matching. Only the unused half are outcomes.
        for amount in ['change','all_pairs']:
            yield rule,half,base,amount,half


def design(d,score,ctrl,indices,rule,half,markers,amount,stage):
    x=features(d,ctrl,rule,half,markers,stage)
    if amount=='none':
        return x
    ix=np.arange(6) if amount=='all_pairs' else indices
    c=score[:,ix].mean(axis=1)
    m=score[:,ix+6].mean(axis=1)
    x['tri_baseline']=c
    x['tri_baseline_sq']=c**2
    if amount!='baseline':
        x['tri_response']=m-c
        x['tri_response_sq']=(m-c)**2
    assert np.isfinite(x.to_numpy()).all()
    return x


def fit(d,logs,tri,stage):
    panels=defaultdict(list)
    diagnostics=[];failure=[];assign=[]
    for ident,h,l,selected,ctrl,check in nominate(d,logs,'internal','k36'):
        base,verify=[np.array([int(k)-1 for k in ident[a].split(',')]) for a in ['control','checked']]
        assert len(set(np.r_[base,verify]))==4
        assert len(h)==len(l)==1451
        for rule,half,markers,amount,profile in terms(stage):
            settings=(rule,half,amount,profile)
            tag=dict(**ident,rule=rule,baseline=half,adjust=amount,profile=profile)
            x=design(d,tri[profile],ctrl,base,rule,half,markers,amount,stage)
            try:
                w,q=balanced(d,h,l,x)
            except (BalanceFailure,PerfectSeparationWarning) as err:
                failure.append(dict(**tag,reason=str(err)))
                continue
            signed=w[:,0]-w[:,1]
            probe=tri[profile]
            control=probe[:,verify].mean(axis=1)
            test=probe[:,verify+6].mean(axis=1)-control
            g=probe[:,6:]-probe[:,:6]
            rpt=dict(**tag,**q,assigned_gap=signed@selected,k36_validation=signed@check,
                  tri_control_validation=signed@control,tri_validation=signed@test,
                  tri_control_base=signed@probe[:,base].mean(axis=1),
                  tri_base=signed@g[:,base].mean(axis=1),
                  tri_control_all=signed@probe[:,:6].mean(axis=1),tri_all=signed@g.mean(axis=1))
            if amount in ['baseline','change']:
                assert abs(rpt['tri_control_base'])<1.e-7
            if amount=='change':
                assert abs(rpt['tri_base'])<1.e-7
            if amount=='all_pairs':
                assert abs(rpt['tri_all'])<1.e-7
            panels[settings].append((w,verify))
            diagnostics.append(rpt)
        print('Position assignments',stage,ident['split'],'successful',len(diagnostics),'failed',len(failure),flush=True)
    assert len(diagnostics)+len(failure)==36*len(list(terms(stage)))
    prefix='tri_within_'+stage+'_'
    write(pd.DataFrame(diagnostics),TAB/(prefix+'support.tsv.gz'))
    write(pd.DataFrame(failure) if failure else pd.DataFrame(columns=['rule','baseline','adjust','profile','reason']),
          TAB/(prefix+'failed.tsv'))
    return panels


def differences(y):
    assert y.shape[1]==12
    return y[:,6:]-y[:,:6]


def validate_held(d,panels,logs,tri,subset):
    # An individual sample stratum contributes only to the rotations for
    # which neither sex-specific index was needed for selection or matching.
    # The all-pairs case is labeled because its own me3 reads enter the model.
    selected=np.ones(len(d),bool) if subset=='all' else ~d.ever_in_gene.to_numpy()
    tests={'k36me2':logs['k36'],'k36me3':tri['intact'],'k36me3_minus_A':tri['A'],'k36me3_minus_B':tri['B']}
    result=[]
    draw=chromosome_draws(d.chrom.to_numpy())
    for label,values in tests.items():
        effect=differences(values)
        contribution=[];boots=[]
        for i in range(6):
            eligible=[w for w,chosen in panels if i in chosen]
            assert len(eligible)==12
            w=np.mean(eligible,axis=0)
            w[~selected]=0.
            np.testing.assert_allclose(w[:,0].sum(),w[:,1].sum(),atol=1.e-10)
            signed=w[:,0]-w[:,1]
            estimate=signed@effect[:,i]/w[:,0].sum()
            boot=draw((signed*effect[:,i])[:,None])/draw(w[:,0,None])
            contribution.append(estimate)
            boots.append(boot[:,0])
        lower,upper=np.quantile(np.mean(boots,axis=0),[.025,.975])
        result.append(dict(marker=label,subset=subset,estimate=np.mean(contribution),chr_low=lower,chr_high=upper,
                         lower=np.min(contribution),upper=np.max(contribution),
                         **{f'id_{j+1}':v for j,v in enumerate(contribution)}))
    return result


def outcomes(d,meta,raw,w,half):
    q,total=gene_terms(d,w)
    draw=chromosome_draws(q.chrom.to_numpy())
    use=chromosome_draws(d.chrom.to_numpy())
    mass=q.mass.to_numpy()
    out={}
    for age in ['early','adult']:
        indices=HALVES[OPPOSITE[half]] if half in HALVES else np.arange(8)
        s=meta[age].iloc[indices].reset_index(drop=True)
        y=raw[age][:,indices]
        arms=total(w[:,:,None]*y[:,None,:])
        z=arms.sum(axis=1)
        high=np.divide(arms[:,0],z,out=np.full_like(z,.5),where=z>0.)
        out[age,'share']=(fraction_ols(100.*high,mass,s,draw),s)
        for scale in ['ratio','meanlog']:
            v,b=population_contrast(y,*w.T,use,statistic=scale,pseudo=.025)
            out[age,scale]=(summarize(v,b,s),s)
    return out


def recurrent(steps,reference=None):
    results=[];samples=[];response={}
    for (age,scale),(point,sample) in steps.items():
        if reference is not None:
            alt,ref=reference[age,scale]
            assert sample.key.equals(ref.key)
            # Subtract the two weighted contrasts within each library and
            # chromosome draw, preserving their dependence.
            v=point[2]-alt[2]
            r=point[0]
            benchmark=r['estimate']-alt[0]['estimate']
            from me1_within import design as fit,uncertainty
            e=fit(sample)(v);margin=uncertainty(e)
            np.testing.assert_allclose(e['estimate'],benchmark,atol=1.e-9)
            b=point[1]-alt[1]
            info=dict(**e,low=benchmark-margin,high=benchmark+margin,
                      chr_low=np.quantile(b,.025),chr_high=np.quantile(b,.975))
            point=(info,b,v,np.split(v,2))
        out=dict(outcome=age,scale=scale,**point[0])
        results.append(out)
        samples.append(pd.DataFrame(dict(sample=sample.key,condition=sample.condition,
                      sex=sample.sex,collection=sample.collection,measure=point[2])).assign(outcome=age,scale=scale))
        response[age,scale]=point
    for scale in ['ratio','meanlog','share']:
        results.append(dict(outcome='adult_minus_early',scale=scale,**interaction(response['early',scale],response['adult',scale])))
    return results,samples


def run(stage):
    d,raw,meta,logs,_=inputs('map30',stage)
    d['first']=d.ordinal.eq(1);d['last']=d.ordinal.eq(d.n_full)
    t=read(TAB/'tri_positions_blocks.tsv.gz')
    assert t[['id','chrom','block','bp']].equals(d[['id','chrom','block','bp']])
    genes=read(TAB/'tri_positions_genes.tsv.gz').set_index('id')
    d['ever_in_gene']=genes.loc[d.id,'ever'].to_numpy()
    assert (d.ever_in_gene|~t.ever).all()
    tri=dict(measurements(t))
    panels=fit(d,logs,tri,stage)
    references={};estimates=[];validated=[];weights=[];libraries=[]
    for (rule,half,amount,profile),items in panels.items():
        if len(items)!=36:
            print('Does not meet all 36 assignments',rule,half,amount,profile,len(items),flush=True)
            continue
        averaged=np.mean([v for v,_ in items],axis=0)
        if amount=='none':
            ref=assignments(d,stage,('map30','internal','k36',rule,half))
            np.testing.assert_allclose(averaged,ref,atol=1.e-10)
        for subset in ['all','no_peak']:
            w=averaged.copy()
            if subset=='no_peak':
                w[d.ever_in_gene]=0.
            mass=w.sum(axis=0)
            np.testing.assert_allclose(mass[0],mass[1],atol=1.e-10)
            assert np.min(mass)>.1
            w/=mass
            hit=w.sum(axis=1)>0
            n=d.loc[hit,'id'].nunique()
            if subset=='all':
                assert n==1451
            label=dict(rule=rule,baseline=half,adjust=amount,profile=profile,subset=subset,
                   n=n,retained=mass[0],tri_reuse=amount=='all_pairs')
            if subset=='all':
                weights.append(d.loc[hit,['id','block']].assign(**label,high=w[hit,0],low=w[hit,1]))
            checks=validate_held(d,items,logs,tri,subset)
            validated.extend([{**label,**row} for row in checks])
            entries=outcomes(d,meta,raw,w,half)
            if amount=='none':
                references[rule,half,subset]=entries
            for base in ['absolute','minus_previous']:
                if amount=='none' and base=='minus_previous':
                    continue
                ref=None if base=='absolute' else references[rule,half,subset]
                point,samples=recurrent(entries,ref)
                estimates.extend([dict(**label,comparison=base,**r) for r in point])
                libraries.extend([q.assign(**label,comparison=base) for q in samples])
        print('Evaluated',rule,half,amount,profile,flush=True)
    prefix='tri_within_'+stage+'_'
    t=pd.DataFrame(estimates)
    k=pd.DataFrame(validated)
    write(t,TAB/(prefix+'effects.tsv'))
    write(k,TAB/(prefix+'validation.tsv'))
    write(pd.concat(weights,ignore_index=True),TAB/(prefix+'weights.tsv.gz'))
    write(pd.concat(libraries,ignore_index=True),TAB/(prefix+'samples.tsv.gz'))
    q=t[(t.comparison=='absolute')&(t.subset=='all')&(t.outcome=='adult')]
    print(q.pivot(index=['rule','baseline','adjust','profile'],columns='scale',values='estimate').round(4).to_string())
    print(k[(k.subset=='all')&(k.rule=='sequence')][['adjust','marker','estimate','chr_low','chr_high']].round(4).to_string(index=False))


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('stage',choices=['initial','all'])
    run(p.parse_args().stage)
