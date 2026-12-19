# reviews/age_transfer/sensitivity.py
"""Scale of two specified OxBS biases needed to explain the primary M/H contrast."""
from pathlib import Path
import numpy as np
import pandas as pd

out=Path(__file__).resolve().parent
data=pd.read_csv(out/'recount.tsv',sep='\t')
main=data.query("selection=='combined' and minimum==1 and rule=='slope'")
v=main.pivot(index='effect',columns='field',values='estimate')
m,h,t=v.loc['Laas_age',['M','H','T']]
assert np.isclose(m+h,t)
for k in ['Laas_age','age_difference']:
    diff=v.at[k,'M_minus_H']
    target=0. if k=='Laas_age' else v.at['evoC_age','M_minus_H']
    shift=diff/2
    f=diff/(diff+2*h)
    assert 0<f<1
    np.testing.assert_allclose((m-shift)-(h+shift),target,atol=1.e-9)
    np.testing.assert_allclose(t-2*h/(1-f),target,atol=1.e-9)
    print(k,'target',target,'OxBS slope-shift bias required',shift,
        'or fraction of H remaining under uniform leakage',f)
