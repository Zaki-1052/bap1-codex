# reviews/synthesis_contacts/code/excess.py
"""Check whether common attenuation of excess contact preference could mimic a range effect."""
import pandas as pd
import numpy as np
from anchors import OUT,SAMPLE
from contrasts import test

z=pd.read_table(OUT/'results/by_library.tsv')
q=z[z.panel.isin(['hub','ordinary','hub_joint','hub_nohox','hub_ring','ac_top','early_hub'])].copy()
q['excess']=q.observed/q.conditional-1
wide=q.pivot(index=['panel','band','scheme'],columns='sample',values='excess')[SAMPLE]
positive=wide.min(axis=1)>0
print('Excluded log comparison if nonpositive excess in any library',wide[~positive])
log=np.log2(wide[positive])
r=[]
for (panel,band,scheme),row in log.iterrows():
    r.append([panel,band,scheme,'single',*row])
    if band=='short':
        for other in ['long','trans']:
            if (panel,other,scheme) in log.index:
                diff=row-log.loc[panel,other,scheme]
                r.append([panel,band+' minus '+other,scheme,'range',*diff])
    if panel=='hub':
        for other in ['ordinary','ac_top']:
            if (other,band,scheme) in log.index:
                diff=row-log.loc[other,band,scheme]
                r.append([panel+' minus '+other,band,scheme,'between',*diff])
m=pd.DataFrame(r,columns=['panel','band','scheme','contrast',*SAMPLE])
rows=[pd.concat([m.iloc[:,:4],v],axis=1) for v in test(m[SAMPLE].to_numpy())]
summary=pd.concat(rows,ignore_index=True)
summary['ratio_excess']=np.exp2(summary.delta_log2)
summary['min95']=np.exp2(summary.lo)
summary['max95']=np.exp2(summary.hi)
summary.to_csv(OUT/'results/excess.tsv',sep='\t',index=False,na_rep='NA')
print(summary.query('scheme=="balanced" and comparison=="adult"')[['panel','band','ratio_excess','min95','max95','two_sided_fraction']].round(4).to_string(index=False))
