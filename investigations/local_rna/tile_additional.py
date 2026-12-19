# investigations/local_rna/tile_additional.py
"""Direct contrasts across DNA directions and contribution of RNA-silent tiles."""
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import t
from common import R,read,write
from summarize import contrast
from tile_summary import RES,PANEL


def direct():
    libs=read(RES/'tile_libraries.tsv.gz',dtype={'split':str})
    m=read(RES/'sample_normalization.tsv')
    metrics=['frag_logmean','frag_meanlog','core1000_logmean','focal_log','outward_log','outward_diff',
             'anti_frag_meanlog','host_frag_meanlog']
    records=[]
    for split in ['11','22']:
        for subset in ['all','distal','distal_outside_ring','distal_intergenic_2kb','distal_unique_intron']:
            k=libs[libs['split'].eq(split)&libs.subset.eq(subset)&libs.metric.isin(metrics)]
            for metric,d in k.groupby('metric'):
                w=d.pivot(index='sample',columns=['direction','flag'],values='value').loc[m.public_name]
                for flag in ['both','k4_alone','ring_alone','neither','ac_loss','no_ac_loss']:
                    if not all((dr,flag) in w for dr in ('gain','loss')):continue
                    obs=w['loss',flag]-w['gain',flag]
                    records.append(dict(split=split,subset=subset,metric=metric,comparison=flag+'_loss_vs_gain',
                                       **contrast(obs.to_numpy())))
                for a,b in [('both','neither'),('both','k4_alone'),('ac_loss','no_ac_loss')]:
                    if not all((dr,flag) in w for dr in ('gain','loss') for flag in (a,b)):continue
                    obs=(w['loss',a]-w['loss',b])-(w['gain',a]-w['gain',b])
                    records.append(dict(split=split,subset=subset,metric=metric,comparison=f'{a}_minus_{b}_loss_vs_gain',
                                       **contrast(obs.to_numpy())))
    write(pd.DataFrame(records),RES/'tile_direction_contrasts.tsv')


def chromosome_jack(group,weights,key,subset):
    def evaluate(mask):
        z=group[mask]
        w=weights[mask]
        q=subset[mask]
        y=z[key].to_numpy()
        denom=w@y
        selected=w[q]@y[q]
        mu_zero=np.average(y[q],weights=w[q]) if q.any() else np.nan
        mu_other=np.average(y[~q],weights=w[~q]) if (~q).any() else np.nan
        return np.array([selected/denom if denom!=0 else np.nan,mu_zero,mu_other,mu_zero-mu_other])
    point=evaluate(np.ones(len(group),bool))
    omit=np.array([evaluate(group.chrom.ne(c).to_numpy()) for c in sorted(group.chrom.unique())])
    # Delete-chromosome jackknife; chromosomes vary in size, descriptive genomic composition sensitivity.
    n=len(omit)
    sd=np.sqrt((n-1)/n*np.sum((omit-omit.mean(axis=0))**2,axis=0))
    hw=t.ppf(.975,n-1)*sd
    return point,point-hw,point+hw


def contributions():
    x=pd.read_parquet(PANEL)
    d=pd.read_parquet(RES/'tile_per_window.parquet')
    assert x.start.equals(d.start) and x.chrom.equals(d.chrom)
    x=pd.concat([x,d.drop(columns=['chrom','start','end'])],axis=1)
    out=[]
    for split in ['11','22','12','21']:
        for direction in ['gain','loss']:
            for name,s in [('all',np.ones(len(x),bool)),
                          ('distal_outside_ring',x.distal&~x.ring_tested),
                          ('distal_outside_ring_intergenic_2kb',x.distal&~x.ring_tested&x.all_body.gt(2000))]:
                for flag in ['both','k4_alone','ring_alone','neither']:
                    q=x[x[direction+split]&s&x['flag_'+flag]]
                    if len(q)==0:continue
                    for selection,m in [('zero_both',q.zero_both.to_numpy()),
                            ('no_repeated_mutant',~(q.mut_frag_raw.ge(5)&q.mut_frag_nlib.ge(3)).to_numpy()),
                            ('validated_focal',q.train_test_focal.to_numpy())]:
                        if not (m.any() and (~m).any()):continue
                        for basis,w in [('tile',np.ones(len(q))),('dyad',q.n.to_numpy())]:
                            obs,lo,hi=chromosome_jack(q,w,'total_adult'+split,m)
                            for metric,p,a,b in zip(['signed_fraction','mean_DNA_selected','mean_DNA_others','mean_difference'],obs,lo,hi):
                                out.append(dict(split=split,direction=direction,subset=name,flag=flag,selection=selection,
                                    weighting=basis,n=len(q),n_selected=int(m.sum()),metric=metric,effect=p,lo=a,hi=b))
    write(pd.DataFrame(out),RES/'tile_DNA_by_RNA.tsv.gz',compression='gzip')


if __name__=='__main__':
    direct()
    contributions()
