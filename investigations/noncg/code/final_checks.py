# investigations/noncg/code/final_checks.py
"""Concentration of predictive information, calibration sensitivities and count checks."""
from pathlib import Path
import os
import numpy as np
import pandas as pd
from scipy.stats import t as tdist
from scipy.optimize import minimize
from heldout import crossfit_ols,stats,OUT
from panel_features import get_frame,HIST
from legacy import HIST as LEGACY_HIST
from calibration import flatten,contrast,RAW,SOURCE

def pooled():
    t=pd.read_parquet(OUT/'GST401_inputs.parquet')
    cols=['row','adult_gst_log','adult_gst_260404_log','GCpct','core_artifact','signal_ok','FDR','nref','ncg','cg_coverage','width']
    cols += ['adult_'+m+'_'+end for m in HIST for end in ['log','mid']]
    d=get_frame('GST401',cols)
    t=t.merge(d,on='row',how='left',validate='one_to_one')
    t['chrom']=t.chr.str.removeprefix('chr').astype(int)
    t['fold5']=(t.chrom-1)%5
    t['common']=t.cg_coverage.fillna(0)
    for tag in ['adult_mCG_diff','adult_hCG_diff']:
        t[tag+'_full']=t[tag].mask(t.nref==0,0)
        t[tag+'_sites']=10*t[tag+'_full']*t.nref/t.width
    original=[k+'_lfc' for k in LEGACY_HIST]+['cg_mc_lfc','cg_hmc_lfc']
    raw=['GCpct','nref','common','n_CAC']+[tag+typ for tag in ['adult_mCG_diff','adult_hCG_diff'] for typ in ['_full','_sites']]
    updated=raw+[k for k in cols if k.startswith('adult_') and 'gst' not in k]
    noncg=['CA_delta','CAC_delta','CTC_delta','CC_delta']
    models={'old':original,'new':updated,'new_CG_only':raw,'new_CG_CAC':raw+['CAC_delta'],'old_CAC':original+['CAC_delta'],
            'new_CAC':updated+['CAC_delta'],'new_CA':updated+['CA_delta'],'CH':noncg,'new_CH':updated+noncg}
    pairs=[('old','old_CAC'),('new','new_CAC'),('new','new_CA'),('new','new_CH'),('CH','new_CH')]
    mask=t.signal_ok&t[sorted(set(c for v in models.values() for c in v))].notna().all(axis=1)
    s=t[mask].copy()
    base_tss=(s.Fold-s.Fold.mean())**2
    out=[];dif=[]
    for target in ['Fold','adult_gst_log','adult_gst_260404_log']:
        pops={'clean':np.ones(len(s),bool),'below_threshold':s.group=='invariant'}
        if target=='Fold':
            pops.update(dense=(s.CAC_n>=10)&(s.CAC_n>=.9*s.n_CAC),no_Ub=s.overlap_K119ub.eq(0),
                        moderate=s.Fold.abs().le(.5),exact401=s.width.eq(401),exclude_chr6_8=~s.chrom.isin([6,8]))
        for label,ix in pops.items():
            sub=s.loc[ix]
            y,pred=crossfit_ols(sub,models,target)
            r,g=stats(y,pred,sub,pairs,dict(outcome=target,subgroup=label,
                                     fraction_of_DiffBind_Fold_SS=base_tss.loc[ix].sum()/base_tss.sum()),ranks=True)
            out.extend(r);dif.extend(g)
    x=pd.DataFrame(out)
    x.to_csv(OUT/'GST401_sensitivity.tsv',sep='\t',index=False)
    pd.DataFrame(dif).to_csv(OUT/'GST401_sensitivity_gain.tsv',sep='\t',index=False)
    print(x.pivot_table(index=['outcome','subgroup','n','fraction_of_DiffBind_Fold_SS'],columns='model',values='R2').round(4).to_string())

def ages():
    x=pd.read_csv(OUT/'GST_library_effects.tsv',sep='\t',dtype={'batch':str})
    y=pd.read_csv(OUT/'motif_matched_contrasts.tsv',sep='\t',dtype={'batch':str})
    out=[]
    for method,z in [('tiles_EM',x.query('population=="all" and selector=="emseq" and context=="CAC"')),
                     ('tiles_WGBS',x.query('population=="all" and selector=="wgbs" and context=="CAC"')),
                     ('pairs_EM',y.query('subset=="main" and level=="difference" and selector=="emseq_CAother" and mark=="gst"')),
                     ('pairs_WGBS',y.query('subset=="main" and level=="difference" and selector=="wgbs_CAother" and mark=="gst"'))]:
        z=z.query('batch=="primary"').set_index('stage')
        a=z.loc['adult']
        for stage in ['P12','P13']:
            b=z.loc[stage]
            change=a.diff_log2ratio-b.diff_log2ratio
            u=a.se**2;v=b.se**2
            df=(u+v)**2/(u**2/a.df+v**2/b.df)
            se=np.sqrt(u+v);half=tdist.ppf(.975,df)*se
            out.append(dict(method=method,earlier=stage,early=b.diff_log2ratio,adult=a.diff_log2ratio,
                            difference=change,se=se,df=df,lo=change-half,hi=change+half))
    a=pd.DataFrame(out)
    a.to_csv(OUT/'GST_age_contrasts.tsv',sep='\t',index=False)
    print(a.round(5).to_string(index=False))

def nonlinear():
    a=pd.read_parquet(SOURCE)
    ix=a.direction.eq('loss').to_numpy()
    g=flatten(a,['gst'])[:,:,:,0]
    m=flatten(a,['dmCG','dCAC'])
    observed=contrast(g[ix].mean(0))
    print('observed',observed)
    rows=[]
    for source in ['other','all']:
        with np.load(RAW/f'calibration_{source}.npz') as data:
            assert np.array_equal(data['row'],a.row.to_numpy())
            oo=a.direction.eq('other').to_numpy()
            for k in data.files:
                if k=='row':continue
                response=data[k]
                delta=contrast(response[ix].mean(0))
                other=contrast(response[oo].mean(0))
                obs_other=contrast(g[oo].mean(0))
                rows.append(dict(training=source,model=k,observed=observed,predicted=delta,observed_other=obs_other,
                                 predicted_other=other,observed_diff=observed-obs_other,predicted_diff=delta-other,
                                 relative_error=(delta-other)-(observed-obs_other)))
    x=pd.DataFrame(rows)
    x.to_csv(OUT/'calibration_relative.tsv',sep='\t',index=False)
    print(x.loc[x.training=='other'].round(4).to_string(index=False))
    # A deliberately simple mean-density scenario. This is not a fit to individual binding curves.
    # Apply an increasing Hill response with a constant background to the group means.
    # A fixed multiplicative zone bias can match a baseline level but cancels in the fold contrast.
    result=[]
    density=m[ix].mean(0)
    baseline=g[ix].mean(0)[0,0]/g[ix].mean(0)[1,0]
    for alpha in [0,.25,.5,1,2,4,10,np.inf]:
        signal=density[:,:,1] if np.isinf(alpha) else density[:,:,0]+alpha*density[:,:,1]
        for power in [1,1.5,2,3,4,6,8]:
            for bg in [0,.01,.05,.1,.2,.5,1]:
                # Scan 161 thresholds, from 0.1× the minimum to 10× the maximum mean substrate density.
                mid=np.geomspace(.1*signal.min(),10*signal.max(),161)
                y=bg+1/(1+(mid[:,None,None]/signal[None,:,:])**power)
                pred=contrast(y)
                for i in range(len(mid)):
                    result.append((alpha,power,bg,mid[i],pred[i],y[i,0,0]/y[i,1,0],baseline*y[i,1,0]/y[i,0,0],abs(pred[i]-observed)))
    h=pd.DataFrame(result,columns=['CAC_weight','exponent','background','threshold','prediction','predicted_control_ratio','required_center_multiplier','error'])
    h.to_csv(OUT/'calibration_hill.tsv.gz',sep='\t',index=False,float_format='%.9g')
    print('mean density proxies, core and flank rows, conditions and two measurements',density)
    print('observed control ratio',baseline)
    print(h.groupby('exponent').agg(min_prediction=('prediction','min'),best_error=('error','min')).round(4))
    print(h.query('error<.05').groupby('exponent').required_center_multiplier.min())

def verify():
    s=pd.read_csv(OUT/'puc19_summary.tsv',sep='\t')
    old=pd.read_csv(OUT.parent/'records/control_prescreen/puc19_summary.tsv',sep='\t')
    assert s.drop(columns='n_candidates').equals(old.drop(columns='n_candidates'))
    print('Direct-read verification identical after corrected ATAC prescreen')
    print(s.groupby(['assay','genotype'])[['pairs','n_positive','junction20','junction20_unique','left40','right40']].sum().to_string())
    q=pd.read_csv(OUT/'GST_bam_qc.tsv',sep='\t')
    assert len(q)==30 and (q.positive_tlen==q.negative_tlen).all() and (q.zero_tlen==0).all() and (q.inverted==0).all()
    print(q[['positive_tlen','low_mapq','unique_fragments']].sum())
    print('median range',q.median_span.min(),q.median_span.max())

if __name__=='__main__':
    verify()
    ages()
    nonlinear()
    pooled()
