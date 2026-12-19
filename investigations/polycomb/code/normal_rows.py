# investigations/polycomb/code/normal_rows.py
"""Check the published 8C and 9C worksheet rows and raw-reference replicate sensitivity.

Keep all physical row numbers, including the unnamed observation. The two
sheets have different row orders and the latter has no gene identifiers.
Exact occurrence counts do not transfer gene identity across the sheets.
"""
from collections import Counter
from itertools import product
import os
from pathlib import Path

import numpy as np
import openpyxl
import pandas as pd
from scipy.stats import spearmanr

from common import hash_file,read,write

TAB=Path(os.environ['PC'])/'results'
BASE=Path(os.environ['PCWORK'])/'parmar'


def sheet(book,key):
    rows=book[key]
    values=list(rows.values)
    expected={
      '8C':['','H3K27me1_ctrl1','H3K27me1_ctrl2','RNAseq_1','RNAseq_2'],
      '9C':['early','late']}
    assert [str(x).strip() if x is not None else '' for x in values[0]]==expected[key]
    headings={'8C':['name','me1_1','me1_2','rna1','rna2'],'9C':['early','late']}[key]
    d=pd.DataFrame(values[1:],columns=headings)
    saved=read(TAB/f'parmar_{key}.tsv.gz',float_precision='round_trip')
    assert len(d)==len(saved)=={'8C':15419,'9C':20994}[key]
    for col in headings:
        if col=='name':
            assert d[col].isna().sum()==1 and d[col].nunique()==15418
            np.testing.assert_array_equal(d[col].fillna(''),saved[col].fillna(''))
        else:
            np.testing.assert_array_equal(d[col].to_numpy(dtype='f8'),saved[col].to_numpy(dtype='f8'))
    d.insert(0,'excel_row',np.arange(len(d))+2)
    return d


def workbook():
    path=BASE/'pgen.1011843.s003.xlsx'
    refs=read(TAB/'parmar_supplements.tsv')
    assert hash_file(path)==refs.loc[refs.path.str.endswith('/'+path.name),'sha256'].item()
    book=openpyxl.load_workbook(path,read_only=True,data_only=True)
    try:
        eight=sheet(book,'8C')
        nine=sheet(book,'9C')
    finally:
        book.close()
    # The source 8C study uses names only. Preserve the exact roster of
    # unambiguous gene mappings used for the comparison with raw signals.
    named=read(TAB/'parmar_remeasured.tsv.gz').set_index('name',verify_integrity=True)
    eight['id_vM25']=eight.name.map(named.id)
    assert eight.id_vM25.notna().sum()==len(named)==11992
    ids=eight.id_vM25.notna()
    assert not eight.loc[ids,'id_vM25'].duplicated().any()
    q=read(TAB/'parmar_supplement_overlap.tsv')
    out=[]
    for label,x in [('me1_1',eight.me1_1),('me1_2',eight.me1_2),('mean',(eight.me1_1+eight.me1_2)/2)]:
        a=Counter(x)
        for tag in ['early','late']:
            b=Counter(nine[tag])
            eight[f'{label}_in_{tag}']=[b[v] for v in x]
            nine[f'{tag}_in_{label}']=[a[v] for v in nine[tag]]
            matches=a&b
            overlap=sum(k for v,k in a.items() if b[v])
            unique=sum(v!=0 and a[v]==b[v]==1 for v in matches)
            allmatches=sum(matches.values())
            ref=q[(q.source==label)&(q.target==tag)].iloc[0]
            assert overlap==ref.same_value_rows and allmatches==ref.maximum_one_to_one
            assert unique==ref.unique_nonzero
            out.append(dict(column_8C=label,column_9C=tag,shared=len(matches),
                         at_least_once=overlap,max_pairs=allmatches,unambiguous_value=unique))
    assert int((nine.late>2*nine.early).sum())==526
    print('Workbook and archived row exports agree. Missing name on 8C row',eight.loc[~eight.name.notna(),'excel_row'].item())
    print(pd.DataFrame(out).to_string(index=False))
    write(eight,TAB/'parmar_sheet8_rows.tsv.gz')
    write(nine,TAB/'parmar_sheet9_rows.tsv.gz')


def replicate_sensitivity(group):
    meta=read(TAB/'normal_course_sources.tsv')
    s=meta[meta.mark.isin(['normal','me1'])].reset_index(drop=True)
    assert s.age.tolist()==['P12','P12','P94','P94']+['P63','P63','P78','P78']*2
    assert s.condition.tolist()==['P12','P12','P94','P94']+['ctrl']*4+['mut']*4
    if group=='sites':
        loc=read(TAB/'normal_site_counts.tsv.gz')
        x=loc[s.key].to_numpy(dtype='f8')
        signal=np.log2(x*1.e6/s.map30.to_numpy()+.25)
    else:
        source=read(TAB/'coding_methyl_forms.tsv.gz')
        if group=='long':
            loc=source[source.expressed&source.gene_bp.ge(100000)]
        else:
            assert group=='all'
            loc=source
        fields=[]
        for mark in ['normal','me1']:
            data=read(TAB/f'coding_{mark}_counts.tsv.gz')
            keep=data[(data.scope=='coding')&(data['mode']=='map30')].set_index('id',verify_integrity=True)
            rows=keep.loc[loc.id]
            np.testing.assert_array_equal(rows.bp,loc.retained_bp)
            fields.append(rows[s.loc[s.mark==mark,'key']].to_numpy(dtype='f8'))
        x=np.column_stack(fields)
        signal=np.log2(x*1.e9/loc.retained_bp.to_numpy()[:,None]/s.map30.to_numpy()[None,:]+.025)
    assert len(loc)=={'sites':4752,'long':1471,'all':17936}[group]
    prior=read(TAB/'normal_course_effects.tsv')
    prior=prior[(prior.population==group)&(prior.method=='observed')&(prior['mode']=='density')&
                  (prior.assignment=='ordered')].set_index('term',verify_integrity=True)
    measured=signal[:,4:]
    average=(measured[:,4:]-measured[:,:4]).mean(axis=1)
    cases=['1','2','both']
    full=signal[:,2:4].mean(axis=1)-signal[:,:2].mean(axis=1)
    for a,b in product(cases,repeat=2):
        idx={'1':[0],'2':[1],'both':[0,1]}
        early=signal[:,idx[a]].mean(axis=1)
        late=signal[:,np.array(idx[b])+2].mean(axis=1)
        delta=late-early
        for method in ['age','age_at_fixed_adult']:
            z=np.column_stack([np.ones(len(loc)),delta])
            if method=='age_at_fixed_adult':
                z=np.column_stack([z,late])
            model=np.linalg.lstsq(z,measured,rcond=None)[0]
            slopes=model[1,4:]-model[1,:4]
            value=np.linalg.lstsq(z,average,rcond=None)[0][1]
            np.testing.assert_allclose(value,slopes.mean(),atol=1.e-10)
            if a==b=='both':
                np.testing.assert_allclose(value,prior.at[method,'estimate'],atol=1.e-10)
            yield dict(group=group,n=len(loc),p12=a,p94=b,term=method,
                rho_vs_both=spearmanr(delta,full).statistic,normal_pearson=np.corrcoef(delta,full)[0,1],
                estimate=value,P63=slopes[:2].mean(),P78=slopes[2:].mean())


if __name__=='__main__':
    workbook()
    outcomes=pd.DataFrame(row for name in ['all','long','sites'] for row in replicate_sensitivity(name))
    assert len(outcomes)==54
    write(outcomes,TAB/'normal_reference_pairs.tsv')
    print(outcomes[(outcomes.term=='age')&outcomes.group.isin(['long','sites'])].round(4).to_string(index=False))

