# investigations/polycomb/code/takei_conditional.py
"""Validate granule imaging contrasts across biological replicates, conditional on H3K27me3."""
import warnings
import argparse

import numpy as np
import pandas as pd

from branches import BalanceFailure, PerfectSeparationWarning, weigh
from age_interaction import estimate
from helpers import TAB,read,write,hash_file
from side_evidence import chromosome_draws,population_contrast
from side_inference import intervals
from takei_sites import balanced,observed
from takei_predict import sites
from takei_rebuild import record
from takei_selected_spots import profile

LABELS={'intensity':'H3K27me2','frequency':'above__H3K27me2','without_K27me3':'tri_di_only',
        'both_marks':'tri_both','cell_weighted':'cell_tri_di_only'}
OTHER=['H3K27me3','H3K27ac','H3K9me3','above__H3K27me3','H4K20me3','SF3A66','RNAPIISer5-P']
RULES=['unweighted','conditional','baseline_A','baseline_B']


def spatial_levels(d,assigned):
    # The two spatial replicates determine membership independently of all genotype labels.
    units=[]
    for rep in [1,2]:
        q=pd.read_parquet(record(rep),use_threads=False)
        t=q[q.cell_type.eq('Granule')].set_index('bin_id').loc[d.bin_id]
        assert t.index.is_unique
        assert t.spots.min()>=30 and t.cells.min()>=10
        x=t[[*LABELS.values(),*OTHER]].reset_index(drop=True)
        if assigned:
            # Replicate the two published populations. Medians use all spots.
            # Fractions have a separate denominator established by reconstruction.
            roster=read(TAB/'takei_assigned_files.tsv').set_index('rep')
            assert hash_file(profile(rep))==roster.at[rep,'sha']
            z=pd.read_parquet(profile(rep),use_threads=False)
            f=z[z.cell_type.eq('Granule')].set_index('bin_id').loc[d.bin_id]
            assert f.spots.min()>=30 and f.cells.min()>=10 and np.all(f.spots<=t.spots)
            for k in ['above__H3K27me2','above__H3K27me3','tri_di_only','tri_both','cell_tri_di_only']:
                x[k]=f[k].to_numpy()
        assert np.isfinite(x.to_numpy()).all()
        units.append(x)
    return units


def stratified(data,marker):
    # Ensure that even the unweighted comparison is assembled from H3K27me3-matched strata.
    # The frequency contrast uses H3K27me3 frequency rather than its intensity median.
    match='H3K27me3' if marker=='H3K27me2' else 'above__H3K27me3'
    groups=pd.qcut(data[match],10,labels=False,duplicates='raise')
    lower=data.groupby(groups)[marker].transform(lambda s:s.quantile(.25))
    higher=data.groupby(groups)[marker].transform(lambda s:s.quantile(.75))
    assert higher.gt(lower).all()
    take=data[marker].le(lower)|data[marker].ge(higher)
    high=data[marker].ge(higher)
    assert high[take].any() and not high[take].all()
    return high,take,groups


def fit(x,rank,meta,high,group,rule):
    if rule=='unweighted':
        fields=x[[]]
    else:
        fields=balanced(x,'Granule_H3K27me2','local')
        for item in ['H3K27me3','above__H3K27me3']:
            fields[item]=meta[item]
            fields[item+'_sq']=meta[item]**2
        fields=pd.concat([fields,pd.get_dummies(group,prefix='stratum',drop_first=True,dtype=float)],axis=1)
    if rule in ['baseline_A','baseline_B']:
        field='me3_a_c' if rule=='baseline_A' else 'me3_b_c'
        fields['control']=x[field]
        fields['control_sq']=x[field]**2
        fields['control_level']=x['control_'+rule[-1]]
        # Pair the control and matched outcome at the same 4,001 bp interval.
    if rank in fields.columns:
        raise ValueError('The ranking variable cannot balance itself')
    with warnings.catch_warnings():
        warnings.simplefilter('error',PerfectSeparationWarning)
        return weigh(high,fields)


def measure(d,profiles,vals,prefix):
    stages=vals[1]
    qc=[];est=[];freq=[];sites=[];missing=[];libs=[]
    for j,p in enumerate(profiles):
        other=profiles[1-j]
        for name,metric in LABELS.items():
            flag,keep,group=stratified(p,metric)
            x=d[keep].reset_index(drop=True)
            top=flag[keep].reset_index(drop=True)
            subset=p[keep].reset_index(drop=True)
            held=other[keep].reset_index(drop=True)
            strata=group[keep].reset_index(drop=True)
            count=vals[0][keep]
            x['control_A']=count[:,8:10].mean(axis=1)
            x['control_B']=count[:,10:12].mean(axis=1)
            draws=chromosome_draws(x.chrom.to_numpy())
            for rule in RULES:
                key=dict(selection=name,assign_rep=j+1,checked_rep=2-j,rule=rule)
                try:
                    h,l,s=fit(x,metric,subset,top,strata,rule)
                except (BalanceFailure,PerfectSeparationWarning) as exc:
                    missing.append(dict(**key,n=len(x),reason=str(exc)))
                    continue
                details=dict(**key,n_total=len(d),n=len(x),n_high=int(top.sum()),n_low=int((~top).sum()),
                         ess_high=1/(h@h),ess_low=1/(l@l),max_smd=s.weighted_smd.abs().max() if len(s) else 0.,
                         selected=(h-l)@subset[metric],checked=(h-l)@held[metric],
                         checked_high=h@held[metric],checked_low=l@held[metric],
                         checked_me3=(h-l)@held['H3K27me3'],checked_me3_fraction=(h-l)@held['above__H3K27me3'],
                         checked_ac=(h-l)@held['H3K27ac'],checked_me2=(h-l)@held['H3K27me2'],
                         diff_K36=(h-l)@x.k36me2_d,shift_ac=(h-l)@x.ac_d,shift_ub=(h-l)@x.ub_d)
                qc.append(details)
                sites.append(x[['landmark','chrom','bin_id']].assign(**key,stratum=strata,upper=h,lower=l))
                for label in ['relative_new','cross','GT1']:
                    y=x[label].to_numpy(dtype=float).reshape(-1,1)
                    delta,bootstrap=population_contrast(y,h,l,draws,'difference')
                    a,b=np.quantile(bootstrap,[.025,.975])
                    freq.append(dict(**key,endpoint=label,n_case=top.sum(),n_alt=(~top).sum(),
                                     events_case=x.loc[top,label].sum(),events_alt=x.loc[~top,label].sum(),
                                     high=h@y[:,0],low=l@y[:,0],difference=delta[0],chr_low=a,chr_high=b))
                for mode in ['ratio','difference','meanlog']:
                    v,b=population_contrast(count,h,l,draws,mode,pseudo=.25)
                    use=(np.r_[0:8,10:12,14:16] if rule=='baseline_A' else
                         np.r_[0:8,8:10,12:14] if rule=='baseline_B' else np.arange(16))
                    early=v[:8];late=v[use[8:]]
                    # Use the held half in a direct comparison if that age's control values were matched.
                    bi=b[:,use]
                    contrast=estimate([early,late])
                    ch=intervals(b,rule)
                    assert bi.shape[1]==len(late)+8
                    a=h@count;u=l@count
                    est.append(dict(**key,mode=mode,**contrast,**ch))
                    for k,title in enumerate(stages):
                        libs.append(dict(**key,mode=mode,sample=title,used=k in use,early=k<8,
                                   ctrl=k%8<4,high=a[k],low=u[k],summary=v[k]))
            print(name,'assignment',j+1,'support failures',len(missing),flush=True)
    values=pd.DataFrame(qc)
    outcomes=pd.DataFrame(est)
    print(values[['selection','assign_rep','rule','n','ess_high','ess_low','selected','checked','checked_me3','checked_me3_fraction']].round(4).to_string(index=False))
    print(outcomes[outcomes['mode'].eq('ratio')][['selection','assign_rep','rule','early','adult',
                  'adult_low','adult_high','adult_chr_low','adult_chr_high']].round(3).to_string(index=False))
    write(values,TAB/f'{prefix}_support.tsv')
    write(outcomes,TAB/f'{prefix}_effects.tsv')
    write(pd.DataFrame(freq),TAB/f'{prefix}_rates.tsv')
    write(pd.DataFrame(libs),TAB/f'{prefix}_libraries.tsv.gz')
    write(pd.concat(sites,ignore_index=True),TAB/f'{prefix}_weights.tsv.gz')
    columns=['selection','assign_rep','checked_rep','rule','n','reason']
    write(pd.DataFrame(missing,columns=columns),TAB/f'{prefix}_unsupported.tsv')


def main(source):
    _,d,_=sites('median')
    assert len(d)==2476 and d.bin_id.is_unique
    profiles=spatial_levels(d,source=='assigned')
    measures=observed(d,'map30')
    assert len(measures[1])==16
    prefix='takei_stratified' if source=='assigned' else 'takei_allspots'
    print('spot selection',source,flush=True)
    measure(d,profiles,measures,prefix)


if __name__=='__main__':
    cli=argparse.ArgumentParser()
    cli.add_argument('source',choices=['assigned','all'])
    main(cli.parse_args().source)
