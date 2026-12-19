# investigations/polycomb/code/marker_part_tests.py
"""Distinguish promoter signal from gene interiors within the same historical H3K27me1 intervals."""
import argparse
import warnings

import numpy as np
import pandas as pd
from scipy.stats import t

from branches import weigh,BalanceFailure,PerfectSeparationWarning
from helpers import TAB,read,write
from marker_parts import MARKS,STRATA,MODES,PARTS
from me1_within import design,uncertainty,delta
from side_evidence import chromosome_draws,population_contrast

AREAS=['promoter','interior','whole']


def signals(label,d):
    s=read(TAB/f'coding_{label}_libraries.tsv')
    q=read(TAB/f'marker_parts_{label}_checks.tsv')
    assert q.key.equals(s.key) and q.sha256.equals(s.sha256)
    if label=='k4':
        s=s.iloc[1:].reset_index(drop=True)
    n=len(s)//2
    assert s.condition.to_list()==['ctrl']*n+['mut']*n
    assert s.collection.iloc[:n].to_list()==s.collection.iloc[n:].to_list()
    assert s.sex.iloc[:n].to_list()==s.sex.iloc[n:].to_list()
    a=read(TAB/f'marker_parts_{label}_counts.tsv.gz')
    for mode in MODES:
        u=a[a['mode'].eq(mode)]
        data={}
        for area in PARTS:
            v=u[u.area.eq(area)].reset_index(drop=True)
            assert v.id.equals(d.id) and v.bp.equals(d[area+'_bp'])
            data[area]=v[s.key].to_numpy(dtype='f8')
        data['whole']=sum(data.values())
        for key,x in data.items():
            assert np.all(x>=0) and np.all(x.sum(axis=0)<=s[mode].to_numpy())
        density={}
        for area in AREAS:
            bp=d.gene_bp if area=='whole' else d[area+'_bp']
            density[area]=data[area]/s[mode].to_numpy()[None,:]*1.e9/bp.clip(lower=1).to_numpy()[:,None]
        yield mode,s,density


def weights(d):
    for first,other in [('gain','other'),('loss','other'),('gain','loss')]:
        valid=d.eligible&d['class'].isin([first,other])
        for rule in ['raw','position','one_coding']:
            keep=valid.copy()
            if rule=='one_coding':
                keep &= d.both_unique
            if rule!='raw':
                keep &= d.unresolved.eq(0.)
            v=d[keep].reset_index(drop=True)
            flag=v['class'].eq(first).to_numpy()
            stamp=dict(first=first,other=other,match=rule,n_first=flag.sum(),n_other=(~flag).sum())
            try:
                if min(stamp['n_first'],stamp['n_other'])<50:
                    raise BalanceFailure('fewer than 50 regions in one group')
                x=pd.DataFrame(index=v.index)
                if rule!='raw':
                    x=v[['ln_bp','hidden','gc','cg','ln_transcripts','two_strands','coding','both_multi']].astype(float)
                    x['ln_promoter']=np.log(v.promoter_bp)
                    x['ln_interior']=np.log(v.interior_bp)
                    for k in ['ln_bp','hidden','gc','cg','ln_promoter','ln_interior']:
                        x[k+'_sq']=x[k]**2
                    x=pd.concat([x,pd.get_dummies(v.chrom,dtype='f8',drop_first=True)],axis=1)
                with warnings.catch_warnings():
                    warnings.simplefilter('error',PerfectSeparationWarning)
                    h,l,b=weigh(flag,x)
                if min(1./(h@h),1./(l@l))<30:
                    raise BalanceFailure('effective size below 30')
            except (BalanceFailure,PerfectSeparationWarning) as exc:
                yield stamp,None,dict(error=str(exc))
                continue
            info=dict(ess_first=1./(h@h),ess_other=1./(l@l),maximum=max(h.max(),l.max()),
                  max_smd=b.weighted_smd.abs().max() if len(b) else 0.,
                  start_bp=(h-l)@v.promoter_bp,inside_bp=(h-l)@v.interior_bp,
                  control_shift=(h-l)@v.Conc_ctrl)
            yield stamp,(keep,v,flag,h,l),info


def coverage(q,flag,h,l,fn,stamp):
    for assay in MARKS:
        for group in STRATA:
            cols=[assay+'_'+group+'_'+k for k in PARTS]
            total=q[cols].sum(axis=1)
            for area in AREAS:
                covered=total if area=='whole' else q[assay+'_'+group+'_'+area]
                bp=q.gene_bp if area=='whole' else q[area+'_bp']
                assert np.all(covered<=bp)
                present=covered.gt(0).to_numpy()
                fraction=(covered/bp).to_numpy()
                y=np.column_stack([present,fraction])
                high=h@y;low=l@y
                a=fn(h[:,None]*y)/fn(h[:,None])
                b=fn(l[:,None]*y)/fn(l[:,None])
                diff=a-b
                lo,hi=np.quantile(diff,[.025,.975],axis=0)
                rl=rh=np.nan
                if (b[:,0]>0).all() and high[0]>0:
                    rl,rh=np.quantile(a[:,0]/b[:,0],[.025,.975])
                yield dict(**stamp,mark=assay,group=group,area=area,first_hits=present[flag].sum(),
                           other_hits=present[~flag].sum(),first_rate=high[0],other_rate=low[0],
                           rr=high[0]/low[0] if low[0]>0 else np.nan,rr_lo=rl,rr_hi=rh,
                           rate_change=high[0]-low[0],rate_lo=lo[0],rate_hi=hi[0],
                           first_fraction=high[1],other_fraction=low[1],difference=high[1]-low[1],
                           diff_lo=lo[1],diff_hi=hi[1])


def summarize(values,boot,s):
    for c in STRATA:
        keep=s.condition.eq(c).to_numpy()
        x=values[keep]
        xbar=x.mean()
        half=t.ppf(.975,len(x)-1)*x.std(ddof=1)/np.sqrt(len(x))
        a,b=np.quantile(boot[:,keep].mean(axis=1),[.025,.975])
        yield dict(group=c,estimate=xbar,low=xbar-half,high=xbar+half,n=len(x),chr_low=a,chr_high=b,
                   minimum=x.min(),maximum=x.max())
    u=design(s)(values)
    e=u['estimate'];v=uncertainty(u)
    a,b=np.quantile(delta(boot),[.025,.975])
    y,z=np.split(values,2)
    yield dict(group='mutant_minus_control',estimate=e,low=e-v,high=e+v,n=len(s),chr_low=a,chr_high=b,
               minimum=z.min()-y.max(),maximum=z.max()-y.min())


def estimate(keep,s,mats,h,l,fn,stamp):
    levels={};draws={}
    results=[];lib=[]
    for area in AREAS:
        y=mats[area][keep]
        a,b=population_contrast(y,h,l,fn,'ratio')
        assert np.isfinite(b).all()
        levels[area]=a;draws[area]=b
        lib.append(pd.DataFrame(dict(key=s.key,group=s.condition,collection=s.collection,
                               level_first=h@y,level_other=l@y,contrast=a)).assign(area=area,**stamp))
    levels['interior_minus_promoter']=levels['interior']-levels['promoter']
    draws['interior_minus_promoter']=draws['interior']-draws['promoter']
    # Within-group enrichment ratios use the very same gene weights for both positions.
    for label,w in [('first',h),('other',l)]:
        x=mats['interior'][keep];z=mats['promoter'][keep]
        k=label+'_interior_over_promoter'
        levels[k]=np.log2((w@x)/(w@z))
        draws[k]=np.log2(fn(w[:,None]*x)/fn(w[:,None]*z))
    np.testing.assert_allclose(levels['interior_minus_promoter'],
             levels['first_interior_over_promoter']-levels['other_interior_over_promoter'],atol=1.e-8)
    for area,v in levels.items():
        assert np.isfinite(draws[area]).all()
        results.extend([dict(**stamp,area=area,**u) for u in summarize(v,draws[area],s)])
    return results,lib


def run(stage):
    d=read(TAB/'marker_parts_sites.tsv.gz')
    assert len(d)==19633 and d.id.is_unique
    info=d.groupby('class').agg(total=('id','size'),n=('eligible','sum'),unique_coding=('both_unique','sum'),
          promoter=('promoter_bp','median'),terminal=('terminal_bp','median'),interior=('interior_bp','median')).reset_index()
    print(info.to_string(index=False),flush=True)
    labels=['me1','ac','adult','k4']+(['ub'] if stage=='all' else [])
    dataset={(label,mode):(s,z) for label in labels for mode,s,z in signals(label,d)}
    support=[];failed=[];mass=[];peak=[];effects=[];raw=[]
    for stamp,bundle,details in weights(d):
        if bundle is None:
            print('unsupported',stamp,details,flush=True)
            failed.append(dict(**stamp,**details))
            continue
        support.append(dict(**stamp,**details))
        keep,v,flag,h,l=bundle
        mass.append(pd.DataFrame(dict(id=v.id,first_weight=h,other_weight=l)).assign(**stamp))
        fn=chromosome_draws(v.chrom.to_numpy())
        peak.extend(coverage(v,flag,h,l,fn,stamp))
        for (label,mode),(s,matrices) in dataset.items():
            records,libs=estimate(keep,s,matrices,h,l,fn,dict(**stamp,mark=label,mode=mode))
            effects.extend(records);raw.extend(libs)
        print('measured',stamp,flush=True)
    prefix='marker_parts_'+stage+'_'
    for name,table in [('groups',info),('coverage',pd.DataFrame(peak)),('effects',pd.DataFrame(effects)),
        ('support',pd.DataFrame(support)),('unsupported',pd.DataFrame(failed,columns=['first','other','match',
          'n_first','n_other','error'])),('weights',pd.concat(mass,ignore_index=True)),
        ('libraries',pd.concat(raw,ignore_index=True))]:
        write(table,TAB/(prefix+name+('.tsv.gz' if name in ['libraries','weights'] else '.tsv')))
    print(pd.DataFrame(effects).query("first=='gain' and other=='other' and mode=='map30' and group=='mut' and match!='one_coding'")[
        ['match','mark','area','estimate','low','high','chr_low','chr_high']].round(3).to_string(index=False))


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('stage',choices=['initial','all'])
    run(p.parse_args().stage)

