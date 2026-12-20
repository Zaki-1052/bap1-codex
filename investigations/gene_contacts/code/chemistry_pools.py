# investigations/gene_contacts/code/chemistry_pools.py
"""Matched-stratum uncertainty for deep EM-seq comparisons of total CG."""
import numpy as np
import pandas as pd
from scipy.stats import t
from inputs import read,save,TARGET

if __name__=='__main__':
    frame=read(TARGET/'chemistry_check.tsv')
    ids=['panel','minimum','ranking','weight','group']
    ans=[]
    for group,d in frame[frame.assay=='EM'].groupby(ids):
        q=d.set_index('measure')
        for measure in ['EM','evoC','EM_minus_evoC','EM_by_depth']:
            pools=['F1','F2','M1','M2']
            obs=q.loc[[measure+'_'+tag for tag in pools]].gap
            val=obs.mean()
            np.testing.assert_allclose(val,q.at[measure,'gap'],atol=1e-9)
            half=t.ppf(.975,3)*obs.std(ddof=1)/2
            ans.append(dict(zip(ids,group,strict=True),assay=measure,mean=val,
                            lo=val-half,hi=val+half,**dict(zip(pools,obs,strict=True))))
    result=pd.DataFrame(ans)
    save(result,'chemistry_pools.tsv')
    print(result.query("panel=='random' and minimum==1 and weight=='paired_genes'").round(4).to_string(index=False))
