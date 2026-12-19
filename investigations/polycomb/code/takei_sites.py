# investigations/polycomb/code/takei_sites.py
"""Relate independent tissue imaging to relative H3K27me3 responses at previously selected summits."""
import argparse
import warnings

import numpy as np
import pandas as pd

from age_interaction import estimate
from branches import weigh, BalanceFailure, PerfectSeparationWarning
from events import compare as frequencies
from fragment_quant import matrix
from helpers import AUTO,TAB,read,write
from side_evidence import chromosome_draws,population_contrast
from side_inference import intervals
from takei_association import MAIN, effects
from takei_predict import sites

EXPOSURES=['Granule_H3K27me2','Granule_H3K27me3','Granule_pol_vs_speckle',
           'PminusG_H3K27me3','specific_H3K27me2','Granule_H4K20me3','Granule_H3K9me3']
BASIC=['Fold','ub_c','ub_d','ac_c','ac_d','n_ac_c','n_ac_d','n_ub_c','n_ub_d','atac_c',
       'lntss','lnref','protein_body','gc','fraction','usable180','hidden','pc_c','rna_cov_mean']


def balanced(d, exposure, mode):
    if mode=='unweighted':
        return d[[]]
    cov=d[BASIC].astype(float).copy()
    for k in ['ub_c','ub_d','ac_c','ac_d','atac_c','lnref','gc','fraction','pc_c']:
        cov[k+'_sq']=cov[k]**2
    if mode=='spatial':
        for k in MAIN:
            if exposure in ['Granule_pol_vs_speckle'] and k in ('RNAPIISer5-P','SF3A66'):
                continue
            if exposure=='PminusG_H3K27me3' and k=='H3K27me3':
                cov['common_K27']=d['Granule_H3K27me3']+d['Purkinje_H3K27me3']
            elif exposure=='specific_H3K27me2' and k=='H3K27me2':
                cov['common_K27']=d['rest_H3K27me2']
            elif exposure!='Granule_'+k:
                cov[k]=d['Granule_'+k]
    return pd.concat([cov,pd.get_dummies(d.chrom,drop_first=True,dtype=float)],axis=1)


def observed(d,mode):
    output=[]
    roster=[]
    for lab in ['early','adult']:
        meta,y=matrix(lab,mode=mode)
        meta=meta.sort_values(['condition','rep']).reset_index(drop=True)
        assert meta.rep.tolist()==[1,2,3,4]*2
        assert meta.condition.tolist()==['ctrl']*4+['mut']*4
        x=y.loc[d.landmark,meta.key].to_numpy()*1.e6/meta.depth.to_numpy()
        output.append(x)
        roster.extend(meta.key)
    return np.column_stack(output),roster


def run(profile):
    all_sites,reps,_=sites(profile)
    records=[];library=[];stored=[];qc=[];unsupported=[];call=[]
    # Standardize the spatial contrasts once per unique enrolled bin. Every site
    # in a bin receives the same value, including in the all-sites sensitivity.
    block=effects(reps).set_index('bin_id')
    added=[key for key in block if key not in reps]
    for label,x in [('single',reps),('all',all_sites)]:
        derived=block.loc[x.bin_id,added].reset_index(drop=True)
        d=pd.concat([x,derived],axis=1)
        assert d.columns.is_unique and set(d.bin_id)==set(block.index)
        if label=='single':
            assert d.bin_id.is_unique
        observed_profiles={mode:observed(d,mode) for mode in ['map30','unique']}
        for exposure in EXPOSURES:
            # Define upper and lower quartile cutoffs by distinct spatial bins.
            rng=d.drop_duplicates('bin_id')[exposure]
            lo,hi=rng.quantile([.25,.75])
            assert hi>lo
            select=(d[exposure]<=lo)|(d[exposure]>=hi)
            subset=d[select].reset_index(drop=True)
            group=subset[exposure]>=hi
            for endpoint in ['relative_new','cross','GT1']:
                summary=frequencies(subset,group,subset[endpoint],endpoint,label)
                if min(summary['events_case'],summary['events_other'])==0:
                    summary['rr_lo']=summary['rr_hi']=np.nan
                call.append(dict(profile=profile,exposure=exposure,**summary))
            for rule in ['unweighted','local','spatial']:
                key=dict(profile=profile,population=label,predictor=exposure,rule=rule)
                try:
                    with warnings.catch_warnings():
                        warnings.simplefilter('error',PerfectSeparationWarning)
                        h,l,checks=weigh(group,balanced(subset,exposure,rule))
                except (BalanceFailure,PerfectSeparationWarning) as error:
                    unsupported.append(dict(**key,reason=str(error)))
                    continue
                draw=chromosome_draws(subset.chrom.to_numpy())
                item=dict(**key,n=len(d),n_bins=len(rng),selected=len(subset),selected_bins=subset.bin_id.nunique(),
                          n_upper=group.sum(),n_lower=(~group).sum(),ess_upper=1/(h@h),ess_lower=1/(l@l),
                          max_smd=checks.weighted_smd.abs().max() if len(checks) else 0.,
                          threshold_high=hi,threshold_low=lo,
                          exposure_high=h@subset[exposure],exposure_low=l@subset[exposure])
                for k in ['ub_d','ac_d','me3_d','e_me3_d','k36me2_d','rna_d','relative_new','cross','fraction',
                          'Granule_H3K27me2','Granule_H3K27me3','Granule_pol_vs_speckle']:
                    item[k]=(h-l)@subset[k].to_numpy(dtype=float)
                qc.append(item)
                stored.append(subset[['landmark','chrom','center','bin_id']].assign(**key,first=h,second=l))
                for mode,(data,ids) in observed_profiles.items():
                    y=data[select]
                    v,boot=population_contrast(y,h,l,draw,statistic='ratio')
                    e=estimate([v[:8],v[8:]])
                    z=intervals(boot,'complete')
                    records.append(dict(**key,mode=mode,**e,**z))
                    high=h@y
                    low=l@y
                    np.testing.assert_allclose(np.log2(high/low),v)
                    for j,k in enumerate(ids):
                        library.append(dict(**key,mode=mode,key=k,high=high[j],low=low[j],observed=v[j]))
            print(label,exposure,len(subset),'unsupported',len(unsupported),flush=True)
    estimates=pd.DataFrame(records)
    selected=estimates[estimates.population.eq('single')&estimates['mode'].eq('map30')]
    print(selected[['predictor','rule','early','adult','adult_low','adult_high','adult_chr_low','adult_chr_high','interaction','low','high']].round(3).to_string(index=False))
    prefix=f'takei_sites_{profile}'
    write(estimates,TAB/f'{prefix}_effects.tsv')
    write(pd.DataFrame(library),TAB/f'{prefix}_samples.tsv.gz')
    write(pd.DataFrame(qc),TAB/f'{prefix}_support.tsv')
    write(pd.DataFrame(call),TAB/f'{prefix}_rates.tsv')
    write(pd.concat(stored,ignore_index=True),TAB/f'{prefix}_weights.tsv.gz')
    write(pd.DataFrame(unsupported,columns=['profile','population','predictor','rule','reason']),TAB/f'{prefix}_unsupported.tsv')


if __name__=='__main__':
    cli=argparse.ArgumentParser()
    cli.add_argument('profile',choices=['median','fraction'])
    run(cli.parse_args().profile)
