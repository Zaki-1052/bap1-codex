# investigations/polycomb/code/visibility_quiet.py
"""Do assay differences at silent loci persist across equally exposed regions of the reference?"""
import warnings

import numpy as np
import pandas as pd
import pysam
from scipy import stats as st

from branches import BalanceFailure, PerfectSeparationWarning, weigh
from helpers import FA, RET, TAB, read, write
from side_evidence import chromosome_draws
from specificity import values
from visibility import COVARIATES


def cohort():
    d=read(TAB/'visibility_quiet.tsv.gz',low_memory=False)
    anchors=pd.read_parquet(RET/'specificity/public_windows.parquet', use_threads=False)
    anchors=anchors.set_index(['landmark','part'],verify_integrity=True).loc[pd.MultiIndex.from_frame(d[['landmark','part']])].reset_index()
    assert d.start.equals(anchors.start) and d.chrom.equals(anchors.chrom) and d.end.equals(anchors.end)
    rna=read(TAB/'quiet_rna_counts.tsv.gz')
    reads=rna.groupby(['landmark','part'])['any'].sum().reindex(pd.MultiIndex.from_frame(d[['landmark','part']]))
    assert reads.notna().all()
    d['silent']=reads.to_numpy()==0
    assert (d.silent&d.both_upper_quartile).sum()==173
    seq=[]
    with pysam.FastaFile(str(FA)) as ref:
        for r in d.itertuples():
            x=ref.fetch(r.chrom,r.start,r.end).upper()
            assert len(x)==4000 and 'N' not in x
            seq.append(((x.count('G')+x.count('C'))/4000,np.log1p(x.count('CG'))))
    d[['gc','cgs']]=np.asarray(seq)
    d['gc_sq']=d.gc**2
    d['cgs_sq']=d.cgs**2
    tracks={}
    for mark,label in [('k36me3','H3K36me3'),('k36me2','H3K36me2'),('me3','H3K27me3')]:
        for gt in ['ctrl','mut']:
            a=values(anchors,mark,gt)
            np.testing.assert_allclose(a.mean(axis=1),d[f'{gt}_{label}_CUT'],rtol=3e-6,atol=3.e-6)
            if mark=='me3' and gt=='ctrl':
                a=a[:,2:]
            tracks[(gt,label,'CUT')]=a
        for stage in ['P21','P7']:
            for frac in ['IP','input']:
                tracks[(stage,label,frac)]=d[[f'{stage}_{label}_{frac}']].to_numpy()
    return d,tracks


def run():
    d,tracks=cohort()
    out=[];meta=[];members=[];failed=[]
    choices={'both_high':(d.both_upper_quartile,d.expressed_3),
             'both_no_RNA':(d.both_upper_quartile&d.silent,d.expressed_3),
             'public_hilo':(d.p21_high,d.p21_low),
             'control_hilo':(d.wt_high,d.wt_low)}
    features={'raw':[], 'visibility':COVARIATES,
              'sequence':COVARIATES+['gc','cgs','gc_sq','cgs_sq']}
    for name,(high,low) in choices.items():
        valid=high|low
        assert not (high&low).any()
        a=d[valid]
        data=a[['landmark','part','chrom','start','end']]
        target=high[valid].to_numpy()
        draw=chromosome_draws(a.chrom.to_numpy())
        for mode,cols in features.items():
            key=dict(test=name,mode=mode,n_case=target.sum(),n_other=(~target).sum())
            try:
                with warnings.catch_warnings():
                    warnings.simplefilter('error',PerfectSeparationWarning)
                    h,l,check=weigh(target,a[cols])
            except (BalanceFailure,PerfectSeparationWarning) as err:
                failed.append(dict(**key,reason=str(err)))
                continue
            assert min(h.sum(),l.sum())>.99
            w=np.column_stack([h,l])
            denominator=draw(w)
            assert denominator.min()>0
            members.append(data.assign(**key,high=h,low=l))
            meta.append(dict(**key,ess_case=1/(h@h),ess_other=1/(l@l),
                  fraction_case=h@a.fraction,fraction_other=l@a.fraction,
                  usable180_case=h@a.usable180,usable180_other=l@a.usable180,
                  gc_case=h@a.gc,gc_other=l@a.gc,max_smd=check.weighted_smd.abs().max() if len(check) else 0.))
            for (group,mark,platform),score in tracks.items():
                y=score[valid]
                u=h@y
                v=l@y
                direct=u/v
                n=score.shape[1]
                half=st.t.ppf(.975,n-1)*direct.std(ddof=1)/np.sqrt(n) if n>1 else np.nan
                nh=draw(h[:,None]*y)/denominator[:,0,None]
                nl=draw(l[:,None]*y)/denominator[:,1,None]
                assert min(u.min(),v.min(),nh.min(),nl.min())>0
                boot=(nh/nl).mean(axis=1)
                out.append(dict(**key,group=group,mark=mark,platform=platform,n=n,
                      numerator=u.mean(),reference=v.mean(),ratio=direct.mean(),low=direct.mean()-half,high=direct.mean()+half,
                      chr_low=np.quantile(boot,.025),chr_high=np.quantile(boot,.975)))
    results=pd.DataFrame(out)
    checks=pd.DataFrame(meta)
    prior=read(TAB/'laas_all_ratios.tsv.gz')
    for r in results[results.test.eq('both_high')&results['mode'].eq('raw')&results.mark.ne('H3K27me3')].itertuples():
        expected=prior[(prior.cohort==r.group)&(prior.mark==r.mark)&(prior.assay==r.platform)&
                         prior.group.eq('both_upper_quartile')].ratio.item()
        np.testing.assert_allclose(r.ratio,expected,rtol=3e-6)
    print(checks.round(4).to_string(index=False))
    print(results[results.mark.eq('H3K36me3')&results.group.isin(['ctrl','P21'])].round(4).to_string(index=False))
    write(checks,TAB/'visibility_quiet_support.tsv')
    write(results,TAB/'visibility_quiet_ratios.tsv')
    write(pd.concat(members,ignore_index=True),TAB/'visibility_quiet_weights.tsv.gz')
    write(pd.DataFrame(failed,columns=['test','mode','n_case','n_other','reason']),TAB/'visibility_quiet_unsupported.tsv')


if __name__=='__main__':
    run()
