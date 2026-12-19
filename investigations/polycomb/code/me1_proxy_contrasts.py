# investigations/polycomb/code/me1_proxy_contrasts.py
"""Quantify the separate proxy fingerprints and the consequences of the cross-collection comparison."""
import numpy as np
import pandas as pd

from helpers import TAB,read,write
from side_evidence import chromosome_draws


def native():
    grid=read(TAB/'me1_proxy_grid.tsv')
    proposals=read(TAB/'me1_proxy_candidates.tsv')
    rows=[]
    for (assay,mode),d in grid.groupby(['assay','mode']):
        assert d.chrom.nunique()==5 and d.candidate.nunique()==8
        assert d.nominated.sum()==5
        assert d.loc[d.nominated,'candidate'].unique().item()==proposals.loc[proposals.track.str.contains('_'+assay+'_'),'nomination'].item()
        # Intervals count spatial heterogeneity conditional on these samples.
        # All other libraries are combined before computing the denominator.
        for comparison,alt in [('all',~d.nominated),('same_genotype',~d.nominated&d.match_genotype)]:
            chosen=d[d.nominated].set_index('chrom')
            others=d[alt].groupby('chrom')[['exclusive_positive','exclusive']].sum().loc[chosen.index]
            obs=np.column_stack([chosen.exclusive_positive,chosen.exclusive,others.exclusive_positive,others.exclusive])
            fn=chromosome_draws(chosen.index.to_numpy())
            x=obs.sum(axis=0)
            b=fn(obs)
            q=x[0]/x[1];a=x[2]/x[3]
            m=b[:,0]/b[:,1];n=b[:,2]/b[:,3]
            assert np.isfinite(m+n).all() and n.min()>0
            diff=np.quantile(m-n,[.025,.975]);rr=np.quantile(m/n,[.025,.975])
            rows.append(dict(assay=assay,mode=mode,comparison=comparison,nominated=chosen.candidate.iat[0],
                      hits=x[0],n=x[1],other_hits=x[2],other_n=x[3],fraction=q,other_fraction=a,
                      diff=q-a,low=diff[0],high=diff[1],rr=q/a,rr_low=rr[0],rr_high=rr[1],n_draw=len(b)))
    table=pd.DataFrame(rows)
    print(table.round(4).to_string(index=False))
    write(table,TAB/'me1_proxy_support.tsv')


def difference():
    d=read(TAB/'me1_proxy_sites.tsv.gz')
    rows=[]
    for label,flag in [('all',np.ones(len(d),bool)),('selected',d.primary),('held',d.primary&d.held)]:
        u=d[flag].copy()
        fn=chromosome_draws(u.chrom.to_numpy())
        denominator=fn(np.ones((len(u),1)))[:,0]
        assert denominator.min()>0
        for term in ['k27me1_d','candidate_pair','opposite_pair','same_pairs','date_component',
                     'other_pairs','other_date','each_P63','each_P78','full_panel',
                     'candidate_minus_joint','candidate_minus_disjoint']:
            if term.startswith('candidate_minus'):
                alt='full_panel' if term.endswith('_joint') else 'other_pairs'
                v=(u.candidate_pair-u[alt]).to_numpy()
            else:
                v=u[term].to_numpy()
            a=fn(v[:,None])[:,0]/denominator
            ci=np.quantile(a,[.025,.975])
            n=v<0
            agree=v*u.k27me1_d.to_numpy()>0
            rows.append(dict(panel=label,variable=term,n=len(v),nchrom=u.chrom.nunique(),
                  mean=v.mean(),low=ci[0],high=ci[1],median=np.median(v),negative=n.sum(),
                  positive=(v>0).sum(),same_proxy_sign=agree.sum(),n_draw=len(a)))
    table=pd.DataFrame(rows)
    print(table[table.panel.eq('selected')].round(4).to_string(index=False))
    write(table,TAB/'me1_proxy_shifts.tsv')


if __name__=='__main__':
    native()
    difference()
