# investigations/polycomb/code/within_contribution.py
"""Decompose a pooled ratio into within-gene redistribution and between-gene abundance terms."""
import argparse

import numpy as np
import pandas as pd
from scipy.special import logit

from coding_joint import interval
from helpers import AUTO,TAB,read,write
from me1_within import HALVES,OPPOSITE,delta,inputs
from within_influence import PRIMARY,assignments,gene_terms

LOG2=np.log(2.)
METRICS=['total','within','amount','fixed_fraction','unweighted_fraction']


def pairs(n):
    assert n%2==0
    a=n//2
    return [(i,j) for i in range(a) for j in range(a,n)]


def amounts(arms,weights,zero='carry',by_gene=False):
    # arms[g,0,s] is the weighted amount from the high side, likewise 1 for low.
    assert np.isfinite(arms).all() and arms.min()>=0 and np.min(weights)>0
    mass=arms.sum(axis=1)
    assert np.all(arms.sum(axis=0)>0)
    alpha=mass/mass.sum(axis=0)
    observed=np.divide(arms[:,0],mass,out=np.full_like(mass,.5),where=mass>0)
    fraction=(alpha*observed).sum(axis=0)
    assert np.min(fraction)>0 and np.max(fraction)<1
    odds=logit(fraction)/LOG2
    ref=arms.sum(axis=0)
    np.testing.assert_allclose(odds,np.log2(ref[0]/ref[1]),atol=1.e-9)
    saved=[];terms=[]
    w=weights/weights.sum()
    for c,m in pairs(arms.shape[-1]):
        p0=observed[:,c];p1=observed[:,m]
        if zero=='carry':
            p0=np.where(mass[:,c]>0,p0,p1)
            p1=np.where(mass[:,m]>0,p1,p0)
        else:
            assert zero=='half'
        d=odds[m]-odds[c]
        diff=fraction[m]-fraction[c]
        slope=d/diff if abs(diff)>1.e-9 else 1./(LOG2*fraction[c]*(1.-fraction[c]))
        within=slope*(alpha[:,c]+alpha[:,m])*.5*(p1-p0)
        amount=slope*(alpha[:,m]-alpha[:,c])*.5*(p1+p0)
        assert abs(d-within.sum()-amount.sum())<1.e-8
        # Here the outcome is the difference in the fraction on the higher
        # H3K36me2 side, on a percentage-point scale. The laboratory-wide
        # normalization of any library cancels from all of the above.
        weighted=100.*w@(p1-p0)
        unweighted=100.*np.mean(p1-p0)
        saved.append(dict(control=c,mutant=m,total=d,within=within.sum(),amount=amount.sum(),
                    fixed_fraction=weighted,unweighted_fraction=unweighted))
        if by_gene:
            terms.append(np.column_stack([within,amount,100.*(p1-p0)]))
    values=pd.DataFrame(saved)
    assert abs(values.total.mean()-delta(odds))<1.e-9
    return values,(np.mean(terms,axis=0) if by_gene else None)


def summary(q,arms,s,zero,subset):
    keep=np.ones(len(q),bool)
    if subset=='observed':
        keep &= (arms.sum(axis=1)>0).all(axis=1)
    elif subset=='no_me3':
        keep &= ~q.adult_ever_any.to_numpy()
    else:
        assert subset=='all'
    n=keep.sum()
    assert n>=100
    genes=q[keep].reset_index(drop=True)
    a=arms[keep]
    weights=genes.mass.to_numpy()
    crossed,local=amounts(a,weights,zero,True)
    # A cross of four-by-four is only a way of writing the original difference
    # of sample means. Leave each sample out once as a sensitivity, not n=16.
    center=crossed[METRICS].mean().to_numpy()
    omit=[]
    for j in range(len(s)):
        take=(crossed.control!=j)&(crossed.mutant!=j)
        omit.append(crossed.loc[take,METRICS].mean().to_numpy())
    omit=np.array(omit)
    jack=[]
    for c in AUTO:
        ix=genes.chrom.ne(c).to_numpy()
        z,_=amounts(a[ix],weights[ix],zero)
        jack.append(z[METRICS].mean().to_numpy())
    jack=np.asarray(jack)
    assert np.isfinite(jack).all()
    support=dict(genes=n,initial_mass=weights.sum(),any_zero=int(((a.sum(axis=1)==0).any(axis=1)).sum()),
        n_control=len(s)//2,n_mutant=len(s)//2)
    point=pd.DataFrame(dict(id=genes.id,contribution_within=local[:,0],
                      contribution_amount=local[:,1],gene_fraction_pp=local[:,2]))
    crossed['sample_control']=s.key.to_numpy()[crossed.control]
    crossed['sample_mutant']=s.key.to_numpy()[crossed.mutant]
    return dict(support=support,center=center,omit=omit,jack=jack),point,crossed


def records(key,est):
    for j,metric in enumerate(METRICS):
        v=est['center'][j]
        lo,hi=interval(v,est['jack'][:,j])
        yield dict(**key,metric=metric,**est['support'],estimate=v,chr_lo=lo,chr_hi=hi,
                   sample_min=est['omit'][:,j].min(),sample_max=est['omit'][:,j].max())


def contrast(key,rule,baseline,d,w,y,s,peaks):
    q,total=gene_terms(d,w)
    q['adult_ever_any']=total((w.sum(axis=1)>0).astype('i4')*peaks.adult_ever.to_numpy())>0
    rows=[];bygene=[];bylib=[]
    for subset,zero in [('all','carry'),('all','half'),('observed','carry'),('no_me3','carry')]:
        stamp=dict(**key,match=rule,baseline=baseline,subset=subset,zero=zero)
        profiles={}
        for assay in ['early','adult']:
            order=HALVES[OPPOSITE[baseline]] if baseline in HALVES else list(range(8))
            arms=total(w[:,:,None]*y[assay][:,None,order])
            meta=s[assay].iloc[order].reset_index(drop=True)
            result,g,x=summary(q,arms,meta,zero,subset)
            rows.extend(records(dict(**stamp,outcome=assay),result))
            if subset=='all' and zero=='carry':
                bygene.append(g.assign(**stamp,outcome=assay))
                bylib.append(x.assign(**stamp,outcome=assay))
            profiles[assay]=result
        e=profiles['early'];a=profiles['adult']
        if subset=='observed':
            # Retention depends on measured signal and can differ by age.
            # Do not define an age interaction across the resulting gene sets.
            continue
        assert e['support']['genes']==a['support']['genes']
        diff=dict(center=a['center']-e['center'],jack=a['jack']-e['jack'],
                  omit=np.vstack([a['omit']-e['center'],a['center']-e['omit']]),
                  support={**a['support'],'any_zero':np.nan})
        rows.extend(records(dict(**stamp,outcome='adult_minus_early'),diff))
    return rows,bygene,bylib


def run(stage):
    d,y,s,_,_=inputs('map30',stage)
    peaks=read(TAB/'within_influence_peaks.tsv.gz')
    assert peaks.block.equals(d.block)
    ref=read(TAB/f'within_orientation_{stage}_effects.tsv')
    rows=[];gene=[];samples=[]
    scenarios=[('sequence','none')]+[(k,i) for k in ['baseline','both']+(['combined','complete'] if stage=='all' else [])
                                 for i in HALVES]
    for rule,half in scenarios:
        w=assignments(d,stage,(*PRIMARY[:3],rule,half))
        key=dict(mode='map30',driver='k36',area='internal')
        out,a,b=contrast(key,rule,half,d,w,y,s,peaks)
        rows.extend(out);gene.extend(a);samples.extend(b)
        for k in ['early','adult','adult_minus_early']:
            value=[r['estimate'] for r in out if r['outcome']==k and r['metric']=='total' and
                   r['zero']=='carry' and r['subset']=='all']
            old=ref[(ref['mode']=='map30')&(ref.area=='internal')&(ref.driver=='k36')&
              (ref.match==rule)&(ref.baseline==half)&(ref.readout==k)&(ref.measure=='ratio')]
            np.testing.assert_allclose(value,old.estimate,atol=1.e-9)
        print(stage,rule,half,'verified',len(out),'decomposed effects',flush=True)
    results=pd.DataFrame(rows)
    write(results,TAB/f'within_contribution_{stage}_summary.tsv')
    write(pd.concat(gene,ignore_index=True),TAB/f'within_contribution_{stage}_genes.tsv.gz')
    write(pd.concat(samples,ignore_index=True),TAB/f'within_contribution_{stage}_samples.tsv.gz')
    print(results.query("match=='sequence' and zero=='carry' and subset in ['all','no_me3']")[
         ['subset','outcome','metric','genes','any_zero','estimate','chr_lo','chr_hi','sample_min','sample_max']].round(4).to_string(index=False))


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('stage',choices=['initial','all'])
    run(p.parse_args().stage)

