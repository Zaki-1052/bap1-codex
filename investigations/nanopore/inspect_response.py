# investigations/nanopore/inspect_response.py
"""Extract an auditable numerical panel of the response and incremental prediction comparisons."""
import pandas as pd
from pathlib import Path

tab=Path(__file__).resolve().parent/'results'
d=pd.read_table(tab/'phenotype_effects.tsv.gz')
q=d[(d.version=='primary')&d['sample'].eq('mean')]
print(q[q.outcome.isin(['total_normal','total_adult','total_interaction'])].pivot(index=['group','variable','outcome'],columns=['model'],values='value').round(4).to_string())
f=d[(d.version=='primary')&d.model.eq('quality')&d.outcome.eq('total_adult')]
print(f.pivot(index=['group','variable'],columns='sample',values='value').round(4).to_string())
print(f[f['sample'].isin(['mean','shift'])][['group','variable','value','lo','hi','split_min','split_max']].round(4).to_string(index=False))
p=pd.read_table(tab/'phenotype_predict.tsv.gz')
p=p[(p.version=='primary')&p.outcome.isin(['total_adult','total_normal'])&p.model.isin(['quality','screen'])]
print(p.pivot(index=['group','outcome'],columns=['model_score','sample','model'],values='value').round(5).to_string())
r=pd.read_table(tab/'phenotype_reliability.tsv.gz')
print(r[(r.version=='primary')].pivot(index=['group','variable'],columns='model',values='value').round(4).to_string())
