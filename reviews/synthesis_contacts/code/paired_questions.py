# reviews/synthesis_contacts/code/paired_questions.py
"""Directly contrast selected and reference contact estimates in each of the same 12 libraries."""
import pandas as pd
from anchors import OUT,SAMPLE
from contrasts import test

a=pd.read_table(OUT/'results/by_library.tsv')
z=pd.read_table(OUT/'results/loops_by_library.tsv')
m=['preference','margins','enrichment']
common=a[a.band=='short'].set_index(['scheme','panel','sample'])[m]
rows=[]
for sel in ['P13','adult']:
    loops=z[z.selection==sel].set_index(['scheme','panel','sample'])[m]
    for series in ['raw','balanced']:
        f=loops.loc[series]
        for c in ['ordinary','hub','all','both_CTCF_other','both_Enh']:
            other=(common.loc[series,c] if c in ['ordinary','hub'] else f.loc[c])
            diff=(f.loc['both_PC']-other).loc[SAMPLE]
            for k in m:
                rows.append([sel,series,c,k,*diff[k].values])
s=pd.DataFrame(rows,columns=['selection','scheme','ref','metric',*SAMPLE])
out=pd.concat([pd.concat([s.iloc[:,:4],r],axis=1) for r in test(s[SAMPLE].to_numpy())],ignore_index=True)
out.to_csv(OUT/'results/loop_differences.tsv',sep='\t',index=False,na_rep='NA')
print(out.query('scheme=="balanced" and comparison=="adult" and metric=="preference"').round(4).to_string(index=False))
