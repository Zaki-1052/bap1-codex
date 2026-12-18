# investigations/noncg/code/combined_check.py
"""Compact checks of locus prevalence and of the archived Section 62 comparison."""
from pathlib import Path
import os
import pandas as pd
import numpy as np
from pilot_extract import OUT
from legacy import OLD,HIST
from panel_features import get_frame
from heldout import crossfit_ols,stats

def run():
    x=pd.read_parquet(OUT/'combined_intervals.parquet',filters=[('feature','=','GST401')])
    cols=['row','Fold','group','nref_200','signal_ok','core_cre','core_artifact','n_CAC','n_CTC','n_CC','n_CA','n_CAother','adult_mCG_diff','adult_hCG_diff','ncg','cg_coverage','overlap_K119ub','overlap_K119ub_up','overlap_K119ub_down']
    d=get_frame('GST401',cols)
    prev=pd.read_parquet(OLD/'signals.parquet')
    t=x.merge(d,on='row',validate='one_to_one').merge(prev,on=['chr','start','end'],validate='one_to_one')
    assert np.allclose(t.Fold,t.prior_Fold) and (t.end-t.start>=401).all()
    t['width']=t.end-t.start
    print('wider than 401 bp',t.loc[t.width!=401].groupby(['group','core_cre']).size())
    t=t.loc[~t.core_cre].copy()
    t['chrom']=t.chr.str.removeprefix('chr').astype(int)
    t['fold5']=(t.chrom-1)%5
    assert len(t)==198758
    contexts=['CAC','CA','CC','CTC','CAother']
    for k in contexts:
        t[k+'_delta']=100*(t[k+'_mut']-t[k+'_ctrl'])/t[k+'_n']
        t[k+'_mid']=50*(t[k+'_mut']+t[k+'_ctrl'])/t[k+'_n']
        t[k+'_dose']=(t[k+'_mut']-t[k+'_ctrl'])*1000/t.width
        assert (t[k+'_n']<=t['n_'+k]).all()
    sets={'noncre':t.row.notna(),'dense':(t.CAC_n>=10)&(t.CAC_n>=.9*t.n_CAC)&(t.CA_n>=.9*t.n_CA),
          'exact401':t.width.eq(401),'noCG':t.nref_200.eq(0)&t.width.eq(401),'sec56_nonincrease':t.cg_mc_log2fc.le(0),
          'sec56_increase':t.cg_mc_log2fc.gt(0),'no_ub':t.overlap_K119ub.eq(0),
          'lower_mCG':(t.ncg>=2)&t.cg_coverage.ge(.75)&t.adult_mCG_diff.lt(0),
          'higher_mCG':(t.ncg>=2)&t.cg_coverage.ge(.75)&t.adult_mCG_diff.gt(0)}
    rows=[]
    for name,mask in sets.items():
        for grp,g in t.loc[mask].groupby('group'):
            for k in contexts:
                z=g.dropna(subset=[k+'_delta'])
                a=z[k+'_delta'].to_numpy()
                h=z.chrom.to_numpy()
                value=a.mean()
                score=np.average(a,weights=z[k+'_n'])
                by=np.bincount(h,weights=a,minlength=20)[1:]
                n=np.bincount(h,minlength=20)[1:]
                loo=(a.sum()-by)/(len(a)-n)
                se=np.sqrt(18*np.var(loo))
                for th in [0,.5,2,5,10]:
                    b=(a>th+1e-6);c=(a< -th-1e-6)
                    ss=np.sqrt(18*np.var((b.sum()-np.bincount(h,weights=b,minlength=20)[1:])/(len(a)-n)))
                    rows.append(dict(subset=name,group=grp,context=k,n_input=len(g),n_with_sites=len(z),
                                     n_sites=int(z[k+'_n'].sum()),mean_sites_per_peak=z[k+'_n'].mean(),n_chrom=(n>0).sum(),
                                     threshold_pp=th,n_increase=int(b.sum()),n_decrease=int(c.sum()),n_within=int((~(b|c)).sum()),
                                     fraction_increase=b.mean(),jack_se_fraction_increase=ss,mean_locus=value,mean_site=score,median=np.median(a),
                                     jack_se_mean=se,jack_lo=value-1.96*se,jack_hi=value+1.96*se))
    p=pd.DataFrame(rows)
    p.to_csv(OUT/'combined_prevalence.tsv',sep='\t',index=False,float_format='%.9g')
    print(p.query('subset=="noncre" and context=="CAC"').round(4).to_string(index=False))
    hist=[k+'_lfc' for k in HIST]
    cg=['cg_mc_lfc','cg_hmc_lfc']
    a={'mc':['cg_mc_lfc'],'CG':cg,'chrom':hist,'combined':hist+cg}
    pairs=[]
    for k in contexts:
        a[k]=[k+'_delta']
        a[k+'_dose']=[k+'_dose']
        a['with_'+k]=hist+cg+[k+'_delta']
        a['with_'+k+'_dose']=hist+cg+[k+'_dose']
        pairs.extend([('combined','with_'+k),('combined','with_'+k+'_dose')])
    a['CH_group']=['CA_delta','CAC_delta','CTC_delta','CC_delta']
    a['all']=hist+cg+a['CH_group']
    pairs.extend([('combined','all'),('CH_group','all'),('with_CA','all')])
    used=sorted(set(c for f in a.values() for c in f))
    s=t.dropna(subset=used).copy()
    y,pred=crossfit_ols(s,a,'Fold')
    b,g=stats(y,pred,s,pairs,dict(feature='GST401',outcome='Fold',method='emseq_combined'),ranks=True)
    pd.DataFrame(b).to_csv(OUT/'combined_heldout.tsv',sep='\t',index=False)
    pd.DataFrame(g).to_csv(OUT/'combined_added.tsv',sep='\t',index=False)
    print(pd.DataFrame(b).round(4).to_string(index=False))
    t[['row','chr','start','end','Fold','group','nref_200','adult_mCG_diff','adult_hCG_diff','cg_mc_log2fc','overlap_K119ub','CA_delta','CAC_delta','CTC_delta','CC_delta','CA_n','CAC_n','n_CAC']+hist+cg].to_parquet(OUT/'GST401_inputs.parquet',index=False,compression='zstd')
if __name__=='__main__':run()
