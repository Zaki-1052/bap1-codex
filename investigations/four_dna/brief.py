# investigations/four_dna/brief.py
"""Compact views of complete tables for the primary investigator."""
from inputs import read, save, T

x=read(T/'effects.tsv.gz')
pair=x.contrast.isin(['discordant','concordant'])
a=x[x.stage.isin(['P12','adult','interaction']) & pair &
    x.form.isin(['T','M','H','share_group','share_region']) & x.method.isin(['frozen','dna'])]
save(a,'paired.tsv')
for stage in ['adult','interaction','P12','adult_ctrl','P12_ctrl']:
    print(stage,flush=True)
    for contrast in ['discordant','concordant']:
        q=x[(x.stage==stage)&(x.contrast==contrast)&(x.method=='dna')&x.form.ne('untyped')]
        print(contrast)
        print(q.pivot(index=['analysis','sites','band'],columns='form',values='value').round(3).to_string())
        if stage=='adult':
            print(q[q.form.isin(['T','M','H','share_group'])][
                ['analysis','band','form','value','chr_lo','chr_hi','pool_lo','pool_hi','b1','b2']].round(3).to_string(index=False))
for case in ['main','genes','sides','remote','body']:
    for label in ['discordant','concordant']:
        d=x[(x.stage=='adult')&(x.contrast==label)&(x.analysis==case)&
            x.form.isin(['T','M','H'])&~x.method.str.contains('minus|published')]
        print(case,label,'adult alternative designs',flush=True)
        print(d.pivot(index=['method','sites'],columns=['band','form'],values='value').round(3).to_string())
for file in ['verified','markers','rna']:
    r=read(T/(file+'.tsv'))
    if 'contrast' in r:r=r[r.contrast.isin(['discordant','concordant'])]
    print(file,r.round(4).to_string(index=False),flush=True)
