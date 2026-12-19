# investigations/polycomb/code/normal_site_qc.py
"""Recover the active-site age comparison from the archived per-library counts.

The fitted gene-level checks are in normal_verify.R. Here the slope uses
residualized age values and a direct prediction by ordinary least squares.
"""
import json
import os
from pathlib import Path

import numpy as np
import pandas as pd
import pyarrow as pa
from scipy.stats import rankdata
import statsmodels.api as sm

from common import read,write,hash_file

pa.set_cpu_count(1)
pa.set_io_thread_count(1)
TAB=Path(os.environ['PC'])/'results'
DATA=Path(os.environ['PCWORK'])/'raw_counts'


def sample_fit(s,values):
    x=pd.DataFrame(dict(mutant=(s.condition=='mut').astype(float)))
    if s.sex.nunique()>1:
        x['male']=(s.sex=='male').astype(float)
    if s.collection.nunique()>1:
        x['collection']=(s.collection==s.collection.iloc[0]).astype(float)
    fit=sm.OLS(np.asarray(values),sm.add_constant(x)).fit()
    assert fit.df_resid>0 and np.isfinite(fit.params).all()
    bounds=fit.conf_int().loc['mutant'].to_numpy()
    return np.array([fit.params['mutant'],*bounds])


def count(d,s):
    values=[]
    for r in s.itertuples(index=False):
        file=DATA/(r.key+'.parquet')
        q=json.loads(file.with_suffix('.json').read_text())
        assert q['sha256']==hash_file(file) and q['map30']==r.map30
        column=pd.read_parquet(file,columns=['landmark','map30_local'],use_threads=False)
        seq=column.set_index('landmark',verify_integrity=True).loc[d.landmark,'map30_local']
        assert len(seq)==4752 and seq.min()>=0
        values.append(seq.to_numpy())
    return np.stack(values,axis=1)


def slope(ages,z):
    late=ages[:,2:].mean(axis=1)
    change=late-ages[:,:2].mean(axis=1)
    centered=change-change.mean()
    endpoint=late-late.mean()
    for term in ['age','age_at_fixed_adult']:
        v=centered.copy()
        if term!='age':
            v-=(centered@endpoint)/(endpoint@endpoint)*endpoint
            np.testing.assert_allclose(v@endpoint,0,atol=1.e-9)
        yield term,(v@z)/(v@v)


def main():
    d=read(TAB/'joint_sites_all.tsv.gz')[['landmark','chrom','center']]
    source=read(TAB/'normal_course_sources.tsv')
    s=source[source.mark.isin(['normal','me1'])].reset_index(drop=True)
    normal=s.mark=='normal'
    main=s[~normal].reset_index(drop=True)
    assert normal.to_list()==[True]*4+[False]*8 and s.key.is_unique
    assert s.condition.to_list()==['P12']*2+['P94']*2+['ctrl']*4+['mut']*4
    y=count(d,s)
    v=y*1.e6/s.map30.to_numpy()
    write(pd.concat([d,pd.DataFrame(y,columns=s.key)],axis=1),TAB/'normal_site_counts.tsv.gz')
    data=read(TAB/'normal_course_effects.tsv')
    comparison=read(TAB/'normal_matched_effects.tsv')
    regions=read(TAB/'normal_matched_weights.tsv.gz')
    records=[]
    for name,matrix in [('density',np.log2(v+.25)),
                 ('half',np.log2((y+.5)*1.e6/s.map30.to_numpy())),
                 ('rank',(rankdata(v,axis=0)-.5)/len(v))]:
        first=matrix[:,normal]
        z=matrix[:,~normal]
        fit=data[(data.population=='sites')&(data.assignment=='ordered')&
                 (data.method=='observed')&(data['mode']==name)].set_index('term')
        for term,slopes in slope(first,z):
            whole=sample_fit(main,slopes)
            expect=fit.loc[term,['estimate','low','high']].to_numpy(dtype='f8')
            discrepancy=np.max(np.abs(whole-expect))
            assert discrepancy<1.e-8
            records.append(dict(scale=name,method=term,n=8,estimate=whole[0],
                  low=whole[1],high=whole[2],max_abs_error=discrepancy))
        observed=comparison[(comparison.population=='sites')&(comparison.comparison=='original')&
              (comparison.scale==name)&(comparison.outcome=='me1')]
        assert len(observed)==7
        for row in observed.itertuples(index=False):
            t=regions[(regions.population=='sites')&(regions.scale==name)&(regions.rule==row.rule)]
            w=t.set_index('landmark',verify_integrity=True).loc[d.landmark]
            assert (w.chrom.to_numpy()==d.chrom).all() and (w.center.to_numpy()==d.center).all()
            use=np.ones(len(main),dtype=bool) if row.held_me1=='both' else main.age.eq(row.held_me1).to_numpy()
            assert use.sum() in [4,8]
            score=(w.upper-w.lower).to_numpy()@z[:,use]
            results=sample_fit(main[use].reset_index(drop=True),score)
            diff=np.max(abs(results-[row.estimate,row.low,row.high]))
            assert diff<1.e-8,(name,row.rule,diff)
            records.append(dict(scale=name,method=row.rule,n=use.sum(),estimate=results[0],
                            low=results[1],high=results[2],max_abs_error=diff))
    report=pd.DataFrame(records)
    assert len(report)==27
    write(report,TAB/'normal_site_verification.tsv')
    print(report.to_string(index=False))


if __name__=='__main__':
    main()

