# investigations/polycomb/code/marker_readouts.py
"""Assess mark abundance at archived H3K27me1 increases, distinct from their change or peak overlap."""
import argparse
import warnings

import numpy as np
import pandas as pd
from scipy.stats import rankdata,t

from branches import weigh,BalanceFailure,PerfectSeparationWarning
from coding_contrasts import fixed_data,sample_design
from helpers import TAB,read,write
from side_evidence import chromosome_draws,population_contrast
from marker_regions import MARKS,STRATA,N

COMPARISONS=[('gain','other'),('loss','other'),('gain','loss')]


def measure(source,label,mode):
    counts,s=fixed_data(label)
    q=counts[counts.scope.eq('ref_raw')&counts['mode'].eq(mode)].set_index('id')
    assert len(q)==len(source)==19633 and q.index.is_unique
    y=q.loc[source.id]
    np.testing.assert_array_equal(y.bp,source.gene_bp)
    mat=y[s.key].to_numpy(dtype=float)
    rates=(mat*1.e6/s[mode].to_numpy())*(1.e3/source.gene_bp.to_numpy())[:,None]
    assert np.min(rates)>=0 and np.isfinite(rates).all()
    return rates,s


def signals(d,stage):
    if stage=='calls':
        return {},None
    marks=['adult','ac','me1']+(['ub'] if stage=='all' else [])
    output={}
    per_gene=[]
    for label in marks:
        for mode in ['map30','unique']:
            x,s=measure(d,label,mode)
            if label=='me1':
                assert len(s)==8
            else:
                assert len(s)==N[label]*2
            for group in STRATA:
                pos=s.condition.eq(group).to_numpy()
                summary=x[:,pos].mean(axis=1)
                # All ranks use the full set of reported autosomal RefSeq spans.
                percentile=100*(rankdata(summary,method='average')-.5)/len(d)
                if mode=='map30':
                    base=label+'_'+group
                    d[base+'_density']=summary
                    d[base+'_rank']=percentile
                    d[base+'_undetected']=summary==0
                    d[base+'_below25']=percentile<25.
                    d[base+'_above75']=percentile>=75.
                per_gene.append(pd.DataFrame(dict(id=d.id,assay=label,mode=mode,group=group,mean_density=summary,
                                    percentile=percentile,zero_libraries=np.sum(x[:,pos]==0,axis=1))))
            output[label,mode]=(x,s,sample_design(s))
    if stage=='all':
        for group in STRATA:
            for suffix in ['below25','above75','undetected']:
                columns=[key+'_'+group+'_'+suffix for key in MARKS]
                d['three_'+group+'_'+suffix]=d[columns].all(axis=1)
    return output,pd.concat(per_gene,ignore_index=True)


def comparisons(d):
    populations={'all':np.ones(len(d),bool),'unique_coding':d.both_unique.to_numpy()}
    for first,other in COMPARISONS:
        for population,flag in populations.items():
            active=flag&d['class'].isin([first,other]).to_numpy()
            x=d[active].reset_index(drop=True)
            high=x['class'].eq(first).to_numpy()
            assert min(high.sum(),(~high).sum())>100
            for method in ['raw','context','start']:
                # Base calls retain every historical interval. For adjustment,
                # exclude unresolved-base intervals because none is represented
                # among the 339 decreases. Do not extrapolate across zero support.
                active=flag&d['class'].isin([first,other]).to_numpy()
                if method!='raw':
                    active&=d.unresolved.eq(0).to_numpy()
                x=d[active].reset_index(drop=True)
                high=x['class'].eq(first).to_numpy()
                stamp=dict(first=first,other=other,population=population,method=method,n_first=high.sum(),n_other=(~high).sum())
                features=['ln_bp','gc','cg','hidden','ln_transcripts','coding','two_strands','both_multi']
                if method=='start':
                    features.append('Conc_ctrl')
                v=x[features].astype(float)
                for k in ['ln_bp','gc','cg','hidden','Conc_ctrl']:
                    if k in v:
                        v[k+'_sq']=v[k]**2
                dummy=pd.get_dummies(x.chrom,dtype=float,drop_first=True)
                v=pd.concat([v,dummy],axis=1) if method!='raw' else v[[]]
                try:
                    with warnings.catch_warnings():
                        warnings.simplefilter('error',PerfectSeparationWarning)
                        h,l,a=weigh(high,v)
                    if min(1./(h@h),1./(l@l))<30.:
                        raise BalanceFailure('effective sample size below 30 in an arm')
                except (BalanceFailure,PerfectSeparationWarning) as e:
                    yield stamp,dict(error=str(e)),None
                    continue
                details=dict(ess_first=1./(h@h),ess_other=1./(l@l),maximum=max(h.max(),l.max()),
                             max_smd=a.weighted_smd.abs().max() if len(a) else 0.,
                             weight_start=(h-l)@x.Conc_ctrl,weight_hidden=(h-l)@x.hidden,
                             weight_length=(h-l)@x.ln_bp)
                yield stamp,details,(active,high,h,l)


def binomial_table(d,case,h,l,resample,key):
    names=[k for k in d.columns if k.endswith(('_any','_none','_all','_all_below_10pct','_below25','_above75','_undetected'))]
    events=d[names].to_numpy(dtype=float)
    assert np.isin(events,[0.,1.]).all()
    actual=h@events;control=l@events
    weighted=resample(h[:,None]*events)/resample(h[:,None])
    baseline=resample(l[:,None]*events)/resample(l[:,None])
    differences=weighted-baseline
    for j,name in enumerate(names):
        estimate=actual[j]-control[j]
        lo,hi=np.quantile(differences[:,j],[.025,.975])
        b=baseline[:,j]
        ratio=result_low=result_high=np.nan
        if control[j]>0:
            ratio=actual[j]/control[j]
            if np.min(b)>0 and min(events[case,j].sum(),events[~case,j].sum())>0:
                result_low,result_high=np.quantile(weighted[:,j]/b,[.025,.975])
        yield dict(**key,measure=name,events_first=int(events[case,j].sum()),events_other=int(events[~case,j].sum()),
                   rate_first=actual[j],rate_other=control[j],difference=estimate,chr_low=lo,chr_high=hi,ratio=ratio,
                   ratio_low=result_low,ratio_high=result_high,zero_control_draws=int((b==0).sum()))


def abundance(y,s,fit,h,l,draw,settings):
    # Separate signal differences within controls and within mutants from
    # changes between them, which use paired arms in each retained library.
    result=[];lib=[]
    for scale in ['ratio','meanlog']:
        a,b=population_contrast(y,h,l,draw,statistic=scale,pseudo=.025)
        assert np.isfinite(a).all() and np.isfinite(b).all()
        hi=h@y;lo=l@y
        info=fit(a,b)
        result.append(dict(**settings,scale=scale,comparison='mutant_minus_control',estimate=info['estimate'],
                       low=info['low'],high=info['high'],chr_low=info['chr_low'],chr_high=info['chr_high'],
                       weighted_first=np.nan,weighted_other=np.nan))
        for label in STRATA:
            ix=s.condition.eq(label).to_numpy()
            mean=a[ix].mean()
            delta=t.ppf(.975,ix.sum()-1)*a[ix].std(ddof=1)/np.sqrt(ix.sum())
            c,d=np.quantile(b[:,ix].mean(axis=1),[.025,.975])
            result.append(dict(**settings,scale=scale,comparison=label,estimate=mean,low=mean-delta,high=mean+delta,
                 chr_low=c,chr_high=d,weighted_first=hi[ix].mean(),weighted_other=lo[ix].mean()))
        for j,r in s.iterrows():
            lib.append(dict(**settings,scale=scale,key=r.key,age=r.age,condition=r.condition,sex=r.sex,
                       collection=r.collection,rep=r.rep,first_level=hi[j],other_level=lo[j],contrast=a[j]))
    return result,lib


def main(stage):
    d=read(TAB/'marker_recovered.tsv.gz')
    audit=read(TAB/'marker_consensus_recovery.tsv')
    checked=audit[audit.chromosomes.eq('autosomes')]
    assert len(checked)==8 and checked.extra.eq(0).all() and checked.missed.eq(0).all()
    assert d.id.is_unique and d.reported.all() and len(d)==19633
    checks=read(TAB/'marker_interval_sizes.tsv')
    for name in MARKS:
        z=checks[checks.mark==name]
        assert set(z.condition)==set(STRATA) and z.archived.gt(0).all()
        for gt in STRATA:
            v=d['same_'+name+'_'+gt+'_fraction']
            assert v.between(0,1).all() and (v>0).any()
    print('Primary peak comparisons use 2-of-n support and 200 bp in each genotype. See marker_consensus_recovery.tsv for the archived subsets.')
    labs,summaries=signals(d,stage)
    fields=[k for k in d if k.endswith(('_fraction','_density','_rank')) and k!='dpa_rank']
    support=[];unsupported=[];weights=[];freq=[];levels=[];details=[];samples=[]
    for key,info,received in comparisons(d):
        if received is None:
            unsupported.append({**key,**info})
            continue
        active,high,h,l=received
        support.append({**key,**info})
        q=d[active].reset_index(drop=True)
        draw=chromosome_draws(q.chrom.to_numpy())
        weights.append(pd.DataFrame(dict(id=q.id,case=h,control=l)).assign(**key))
        freq.extend(binomial_table(q,high,h,l,draw,key))
        value=q[fields].to_numpy(dtype=float)
        contrast,bootstrap=population_contrast(value,h,l,draw)
        for j,metric in enumerate(fields):
            lower,upper=np.quantile(bootstrap[:,j],[.025,.975])
            details.append(dict(**key,field=metric,first_mean=h@value[:,j],other_mean=l@value[:,j],
                             diff=contrast[j],chr_low=lower,chr_high=upper,
                             median_first=np.median(value[high,j]),median_other=np.median(value[~high,j])))
        for (label,mode),(signals0,meta,fit) in labs.items():
            test,raw=abundance(signals0[active],meta,fit,h,l,draw,dict(**key,mark=label,mode=mode))
            levels.extend(test)
            samples.extend(raw)
        print('finished',key,'effective',round(info['ess_first']),round(info['ess_other']),flush=True)
    base='marker_checked_'+stage+'_'
    print('unsupported comparisons',unsupported)
    u=pd.DataFrame(unsupported)
    if u.empty:
        u=pd.DataFrame(columns=['first','other','population','method','n_first','n_other','error'])
    write(u,TAB/(base+'unsupported.tsv'))
    write(pd.DataFrame(support),TAB/(base+'support.tsv'))
    write(pd.DataFrame(freq),TAB/(base+'rates.tsv'))
    write(pd.DataFrame(details),TAB/(base+'means.tsv'))
    write(pd.concat(weights,ignore_index=True),TAB/(base+'weights.tsv.gz'))
    write(d[d.M25_gene.isin(['Reck','Plxnb1','Elovl2','Syt1'])],TAB/(base+'examples.tsv'))
    if labs:
        write(summaries,TAB/(base+'density.tsv.gz'))
        write(pd.DataFrame(levels),TAB/(base+'effects.tsv'))
        write(pd.DataFrame(samples),TAB/(base+'libraries.tsv.gz'))


if __name__=='__main__':
    a=argparse.ArgumentParser()
    a.add_argument('stage',choices=['calls','initial','all'])
    main(a.parse_args().stage)
