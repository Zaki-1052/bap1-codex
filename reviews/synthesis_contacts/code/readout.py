# reviews/synthesis_contacts/code/readout.py
"""Generate small tables for the text and conduct sensitivity to one coverage-inferred male at P13."""
from pathlib import Path
import platform
from importlib.metadata import version
import pandas as pd
import numpy as np

OUT=Path(__file__).resolve().parents[1]
R=OUT/'results'
for v in ['numpy','scipy','pandas','matplotlib','h5py','pyBigWig','openpyxl','pyarrow']:
    print(v,version(v))
print(platform.python_version())
x=pd.read_table(R/'by_library.tsv')
q=x[x.panel.isin(['hub','ordinary','hub_ring','hub_joint','ac_top','hub_nohox','early_hub']) & x.scheme.eq('balanced')].copy()
y=q.groupby(['panel','band','age','genotype']).preference.agg(['min','mean','max'])
y=np.exp2(y)
y.to_csv(R/'group_ranges.tsv',sep='\t')
for age in ['adult','P13']:
    for band in ['trans','long']:
        assert y.loc[('hub',band,age,'ctrl'),'min']>y.loc[('hub',band,age,'mut'),'max']
sub=x[(x['sample']!='P13_mut_M3')&(x.age=='P13')&(x.panel=='hub')]
r=sub.groupby(['band','scheme','genotype']).preference.agg(['size','mean']).unstack('genotype')
assert (r['size'].ctrl==3).all() and (r['size'].mut==2).all()
out=r['mean'].copy()
out['pct']=np.expm1(np.log(2)*(out.mut-out.ctrl))*100
print('P13 leave M3 mutant out',out.round(5))
out.to_csv(R/'P13_without_mut_M3.tsv',sep='\t')
c=pd.read_table(R/'contrasts.tsv')
sel=c[(c.panel.isin(['hub','ordinary','hub_joint','ac_top','hub_ring','hub_nohox','early_hub']))&
      c.scheme.eq('balanced')&c.metric.eq('preference')&c.comparison.ne('adult_minus_P13')&
      c.band.isin(['short','long','trans','middle'])].copy()
sel['control']=np.exp2(sel.ctrl_log2)
sel['mutant']=np.exp2(sel.mut_log2)
sel=sel[['panel','band','comparison','control','mutant','pct','pct_lo','pct_hi','two_sided_fraction']]
print(sel[sel.panel=='hub'].round(3))
sel.to_csv(R/'preference.tsv',sep='\t',index=False)
z=pd.read_table(R/'marks_by_library.tsv')
r=z[(z.assay=='ub')&(z.reference=='adult')&(z['mask']=='complete')].groupby(['stage','batch','condition']).value.mean().unstack()
r['contrast']=r.mut-r.ctrl
assert (r.contrast<0).all()
r.to_csv(R/'ub_by_date.tsv',sep='\t')
print('Strong versus ordinary change in within-library H2AK119ub ratio',r.round(3))
with (OUT/'checks/geometry.tsv').open() as h:
    g=pd.read_table(h)
n=g[g.geometry=='full'].groupby('stage').sign_diff.agg(['size','sum'])
assert n['sum'].sum()==0 and n['size'].sum()==72
print(n)
