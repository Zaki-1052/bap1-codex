# investigations/polycomb/code/methyl_probe.py
"""Inspect columns and orientation for the existing source arrays before the handoff."""
from methyl_disjoint import source
from me1_forecast import panels
from helpers import TAB,read

d,m,k,follow=source('main')
print(d.dtypes.to_string())
print(d.shape,m.shape,k.shape,follow.shape)
print(d.isna().sum().loc[lambda v:v>0].to_string())
print(d[['landmark','chrom','center']].head().to_string())
print(follow.columns.tolist())
p,s=panels(d,'map30')
for name in s:
    print(name,s[name].columns.to_list(),s[name].key.tolist(),p[name].shape)
print(read(TAB/'methyl_keys_main.tsv').landmark.equals(d.landmark))

