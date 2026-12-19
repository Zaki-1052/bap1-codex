# investigations/nanopore/overview.py
"""Small numerical tables for the main findings and plots."""
import pandas as pd
import numpy as np
from pathlib import Path

tab=Path(__file__).resolve().parent/'results'
group=['all','stable','gain','loss','gain_both','gain_neither','gain_ac_loss','gain_ac','loss_ac_loss','loss_ac']
core=pd.read_table(tab/'core_slopes.tsv.gz')
contrasts=pd.read_table(tab/'core_differences.tsv.gz')
scales=pd.read_table(tab/'scale_contrasts.tsv.gz')
for src in [core,contrasts]:
    q=src[(src.version=='primary')&src['sample'].eq('mice')]
    if src is core:q=q[q.group.isin(group)]
    keep=((q.model=='common')&(q.predictor.isin(['A','TM'])))|((q.model=='marginal')&(q.predictor.isin(['A','TM'])))
    print(q[keep&q.outcome.isin(['H','T','share_weighted'])].pivot(index=['kind','group'],columns=['predictor','model','outcome'],values='value').round(3).to_string())
x=core[(core.version=='primary')&(core.kind=='dyad')&(core.group.isin(group))&(core.model=='level')]
print(x[x['sample'].isin(['mice','P12_control','adult_control','adult_mutant','adult_mutant_minus_adult_control'])&x.outcome.isin(['T','H','M','share_weighted'])].pivot(index=['group'],columns=['sample','outcome'],values='value').round(2).to_string())
q=core[(core.version=='primary')&core['sample'].eq('mice')&(core.model=='common')&core.group.isin(['stable','gain','loss'])&core.predictor.isin(['TM','A'])&core.outcome.isin(['T','H','M','amount','composition','share_weighted','failed','valid'])]
print(q[['kind','group','predictor','outcome','value','lo','hi','split_lo','split_hi']].round(3).to_string(index=False))
print(scales[(scales['sample']=='mice')&(scales.version=='primary')&(scales.model=='common')&scales.group.isin(['gain','loss'])&scales.outcome.isin(['H','T'])].round(3).to_string(index=False))
x.to_csv(tab/'levels.tsv',sep='\t',index=False)
q.to_csv(tab/'key_slopes.tsv',sep='\t',index=False)
