# investigations/polycomb/code/position_marks.py
"""Use fixed genomic weights for each mark assayed on the two sides of the K36me2 comparison."""
import argparse

import numpy as np
import pandas as pd
from scipy.stats import t

from helpers import AUTO,TAB,read,write
from me1_within import HALVES,OPPOSITE,inputs,delta,interaction
from side_contribution import summed,chromosome_draws,fraction_ols,REGIONS
from within_influence import assignments,gene_terms


def gene_weights(stage,d):
    yield 'sequence','none',assignments(d)
    if stage=='all':
        # The ac and ub summary adjustment does not include H3K27me1.
        # The per-library adjustment is a separate sensitivity with both
        # methylation controls and H3K27me3 in the other half as outcome.
        more=read(TAB/'within_adjusted_all_weights.tsv.gz')
        index=pd.Index(d.block)
        for half in HALVES:
            yield 'activity',half,assignments(d,'all',('map30','internal','k36','activity',half))
            x=more[(more.balance=='library')&(more.baseline==half)]
            i=index.get_indexer(x.block)
            assert len(i)>0 and min(i)>=0 and x.block.is_unique
            np.testing.assert_array_equal(d.id.to_numpy()[i],x.id)
            w=np.zeros((len(d),2));w[i]=x[['high','low']].to_numpy()
            np.testing.assert_allclose(w.sum(axis=0),1.)
            yield 'complete',half,w


def gene(stage,d,data,meta):
    record='all' if stage=='all' else 'initial'
    ref=read(TAB/f'within_orientation_{record}_effects.tsv')
    ref=ref[(ref['mode']=='map30')&(ref.area=='internal')&(ref.driver=='k36')&(ref.measure=='ratio')]
    if stage=='all':
        added=read(TAB/'within_adjusted_all_effects.tsv')
        added=added[(added.balance=='library')&(added.measure=='ratio')]
        ref=pd.concat([ref[ref.match!='complete'],added],ignore_index=True)
    for tag,half,w in gene_weights(stage,d):
        q,total=gene_terms(d,w)
        assert len(q)==1451
        for name,y in data.items():
            s=meta[name]
            if name in ['early','adult'] and half in HALVES:
                i=HALVES[OPPOSITE[half]]
                y=y[:,i]
                s=s.iloc[i].reset_index(drop=True)
            m=total(w[:,:,None]*y[:,None,:])
            expected=None
            if tag=='complete' and name not in ['early','adult']:
                expected=0.
            elif name!='normal' or stage=='all':
                point=ref[(ref.baseline==half)&(ref.match==tag)&(ref.readout==name)]
                expected=point.estimate.item()
            stamp=dict(region='gene',match=tag,baseline=half,marker=name,
                   conditioned=tag=='complete' and name not in ['early','adult'] or tag=='activity' and name in ['ac','ub'])
            yield stamp,q,s,m,expected


def side_inputs(stage,data,meta):
    d=read(TAB/'side_measures.tsv.gz')[['landmark','chrom','center']]
    w=read(TAB/'side_refit_weights.tsv.gz')
    w=w[w.scope.isin(['complete','within_gene'])].copy()
    w['scope']=w.scope.replace({'complete':'sequence'})
    prior=read(TAB/'side_raw_inference.tsv.gz')
    prior=prior[(prior.driver=='k36me2')&(prior.model=='local')&(prior.frac==.25)&
                (prior['mode']=='map30')&(prior.measure=='ratio')]
    # Additional adjustment for mean counts and log counts in individual
    # libraries. A matched signal has expected pooled log ratio exactly zero.
    if stage=='all':
        further=read(TAB/'condition_counts_triple_weights.tsv.gz')
        further=further[(further.region!='center')&further.adjust.isin(['ac_ub','ac_ub_me1'])]
        assert len(further)==len(REGIONS)*2*len(d)
        extra=further.rename(columns={'adjust':'scope','first':'left','second':'right'})
        w=pd.concat([w,extra],ignore_index=True)
        adjusted=read(TAB/'condition_counts_triple_estimates.tsv')
        adjusted=adjusted[(adjusted.summary=='ratio')&(adjusted['mode']=='map30')&(adjusted.comparison=='absolute')]
    assert w.groupby(['region','scope']).landmark.nunique().equals(w.groupby(['region','scope']).size())
    for name in data:
        panel=read(TAB/f'side_{name}_counts.tsv.gz')
        s=meta[name]
        assert panel.landmark.equals(d.landmark)
        depth=read(TAB/f'side_{name}_depth.tsv')
        assert s.key.equals(depth.key) and s.map30.equals(depth.map30)
        if name not in ['early','adult']:
            p=read(TAB/f'side_{name}_fixed.tsv.gz')
            p=p[(p['mode']=='map30')&(p.summary=='ratio')]
        for (area,tag),group in w.groupby(['region','scope']):
            q=group.set_index('landmark').reindex(d.landmark)[['left','right']].fillna(0.).to_numpy()
            np.testing.assert_allclose(q.sum(axis=0),[.5,.5])
            use=q.sum(axis=1)>0
            active=d[use].assign(mass=q[use].sum(axis=1)).copy().reset_index(drop=True)
            assert len(active)>200 and set(active.chrom)==set(AUTO)
            local={(area,side):panel[[f'map30_{area}_{side}_{key}' for key in s.key]].to_numpy()
                   for side in ['left','right']}
            mat=summed(q,local,area)[use]
            expected=None
            matched=tag.split('_') if tag.startswith('ac_ub') else []
            if name in matched:
                expected=0.
            if tag in ['sequence','within_gene']:
                label='complete' if tag=='sequence' else 'within_gene'
                if name in ['early','adult']:
                    a=prior[(prior.scope==label)&(prior.region==area)&(prior['where']==area)]
                    expected=a[name].item()
                else:
                    expected=p[(p.group==label)&(p.area==area)].estimate.item()
            elif name in ['early','adult']:
                expected=adjusted[(adjusted.region==area)&(adjusted.adjust==tag)][name].item()
            stamp=dict(region=area,match=tag,baseline='none',marker=name,conditioned=name in matched)
            yield stamp,active,s,mat,expected


def evaluate(stamp,d,s,m,expected):
    total=m.sum(axis=1)
    high=m[:,0]
    assert np.isfinite(m).all() and m.min()>=0
    h,l=m.sum(axis=0)
    assert min(h.min(),l.min())>0.
    ratio=delta(np.log2(h/l))
    if expected is not None:
        np.testing.assert_allclose(ratio,expected,atol=1.e-8)
    mass=d.mass.to_numpy()
    assert (mass>0).all() and np.isclose(mass.sum(),1.)
    share=100.*np.divide(high,total,out=np.full_like(high,.5),where=total>0.)
    assert np.all((share>=0)&(share<=100))
    primary=None;results=[];samples=[]
    for zero in ['half','observed']:
        keep=(total.min(axis=1)>0) if zero=='observed' else np.ones(len(d),dtype=bool)
        if keep.sum()<100:
            raise ValueError(('low support',stamp,zero,keep.sum()))
        w=mass[keep]/mass[keep].sum()
        draw=chromosome_draws(d.chrom.to_numpy()[keep])
        report=fraction_ols(share[keep],w,s,draw)
        if zero=='half':
            primary=report
        extra={}
        for j,values in enumerate(report[3]):
            width=t.ppf(.975,len(values)-1)*np.std(values,ddof=1)/np.sqrt(len(values))
            extra['level'+str(j+1)+'_lo']=values.mean()-width
            extra['level'+str(j+1)+'_hi']=values.mean()+width
        tag=dict(**stamp,zero=zero,n=keep.sum(),n_all=len(d),mass=mass[keep].sum(),effective=1./(w@w),
                 libraries=len(s),prior_check=expected is not None,pooled_ratio_all=ratio)
        results.append(dict(**tag,**report[0],**extra))
        samples.append(pd.DataFrame(dict(key=s.key,condition=s.condition,sex=s.sex,collection=s.collection,
                       sample_fraction=report[2],sample_ratio_all=np.log2(h/l))).assign(**tag))
    return primary,results,samples


def run(stage):
    d,raw,meta,_,_=inputs('map30',stage)
    data={k:v for k,v in raw.items() if k!='k36'}
    base=read(TAB/'side_contribution_fixed.tsv')
    base=base[(base.region==base['where'])&(base.method=='half')]
    genes=read(TAB/'within_contribution_fixed.tsv')
    genes=genes[genes.method.eq('half')]
    age={};out=[];samples=[];comp=[];tested=0
    for source in [gene(stage,d,data,meta),side_inputs(stage,data,meta)]:
        for stamp,q,s,m,expected in source:
            current,rows,tbl=evaluate(stamp,q,s,m,expected)
            marker=stamp['marker']
            if expected is not None:
                tested+=1
            if marker in ['early','adult']:
                key=(stamp['region'],stamp['match'],stamp['baseline'])
                age[key,marker]=current
                if key[1] in ['sequence','within_gene']:
                    if key[0]=='gene':
                        previous=genes[genes.age==marker]
                    else:
                        name='complete' if key[1]=='sequence' else key[1]
                        previous=base[(base.region==key[0])&(base.scope==name)&(base.age==marker)]
                    for item in ['estimate','low','high','first','second','chr_low','chr_high']:
                        np.testing.assert_allclose(current[0][item],previous[item].item(),atol=1.e-8)
            out.extend(rows);samples.extend(tbl)
    for (key,label),src in age.items():
        if label=='early':
            later=age[key,'adult']
            comp.append(dict(region=key[0],match=key[1],baseline=key[2],**interaction(src,later)))
    t=pd.DataFrame(out)
    write(t,TAB/f'position_marks_{stage}_effects.tsv')
    write(pd.concat(samples,ignore_index=True),TAB/f'position_marks_{stage}_samples.tsv.gz')
    write(pd.DataFrame(comp),TAB/f'position_marks_{stage}_age.tsv')
    print('Cross-checked',tested,'pooled ratios and all original P12 and adult estimates',flush=True)
    print(t[(t.zero=='half')&(t.match=='sequence')][['region','n','marker','first','second','estimate','low','high',
                            'chr_low','chr_high','pooled_ratio_all']].round(4).to_string(index=False))


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('stage',choices=['initial','normal','all'])
    run(p.parse_args().stage)
