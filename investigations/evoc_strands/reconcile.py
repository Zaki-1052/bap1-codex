# investigations/evoc_strands/reconcile.py
"""Compare QR and normal equations by library and compute developmental contrasts again."""
from common import *
T=R/'investigations/evoc_strands/results'
x=read(T/'independent_fits.tsv').rename(columns={'constant':'intercept'})
k=['group','sample','screen','sex','rule','field']
ij=['intercept','A','B','TM','D1','shift_A','shift_TM']
a=read(T/'measurements.tsv.gz')
b=read(T/'estimates.tsv.gz')
merged=pd.merge(x,a,on=k,validate='one_to_one',suffixes=('_R','_py'))
assert len(merged)==len(x)==384 and x['sample'].nunique()==16
np.testing.assert_array_equal(merged.available_R,merged.available_py)
for key in ij:
    d=abs(merged[key+'_R']-merged[key+'_py'])
    print('checked',len(d),key,'max abs',d.max())
    assert d.max()<1.e-9
fields=[]
for (rule,field),part in x.groupby(['rule','field']):
    data=part.groupby(['age','genotype'])[ij].mean()
    age0=data.loc['P12','mut']-data.loc['P12','ctrl']
    age1=data.loc['adult','mut']-data.loc['adult','ctrl']
    move=data.loc['adult','ctrl']-data.loc['P12','ctrl']
    mut=data.loc['adult','mut']-data.loc['P12','mut']
    for name,z in [('P12',age0),('adult',age1),('normal',move),('mut_age',mut),('interaction',mut-move)]:
        goal=b.query("rule==@rule and field==@field and contrast==@name and group=='gain'").set_index('term')
        np.testing.assert_allclose(goal.loc[ij,'value'],z,atol=1.e-8,rtol=0.)
        fields.append(dict(rule=rule,field=field,contrast=name,n_control=part[part.age=='adult'].available.min(),
                           **z.to_dict()))
    np.testing.assert_allclose(mut-move,age1-age0)
q=pd.DataFrame(fields).drop(columns='n_control')
write(q,T/'reconciled_effects.tsv')
print(q.pivot(index=['rule','field'],columns='contrast',values='A').round(6))
print('confirmed',len(x),'fits including 7 coefficients, and',len(q)*len(ij),'contrasts')
print(x[x.field=='T'].groupby(['rule','age','genotype']).available.agg(['min','max']))
