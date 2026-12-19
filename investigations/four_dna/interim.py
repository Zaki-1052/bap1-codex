# investigations/four_dna/interim.py
"""Review primary estimates while auxiliary sensitivity jobs finish."""
from effects import *
rows=[]
published(rows)
for case,(panel,bands,models) in ANALYSES.items():
    t,_,dna=measurements(roster(panel),bands)
    m,typed=slopes(t,dna,result_weights(case,'dna',t))
    report(rows,dict(analysis=case,method='dna',sites=len(t),typed=typed.sum()),m)
x=pd.DataFrame(rows)
a=x[(x.stage=='adult')&x.contrast.isin(['discordant','concordant'])&
    x.form.isin(['T','M','H','share_group'])&(x.method=='dna')]
print(a[['analysis','band','contrast','form','value','chr_lo','chr_hi','b1','b2']].round(3).to_string(index=False))
