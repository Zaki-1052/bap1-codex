# investigations/polycomb/code/k36_profile_counts.py
"""Confirm P21 context assignments and effective group sizes from independent ChIP columns."""
import numpy as np
import pandas as pd
from helpers import TAB,read,write


def main():
    t=read(TAB/'laas_all_regions.tsv.gz',low_memory=False)
    d=read(TAB/'methyl_keys_main.tsv')
    x=t[t.landmark.str.startswith('ub_')].set_index('landmark',verify_integrity=True).loc[d.landmark]
    w=read(TAB/'k36_overlap_weights.tsv.gz')
    w=w[(w.definition=='adj_joint')&(w.method=='matched')].set_index('landmark').loc[d.landmark]
    marks=['P21_H3K27me3','P21_H3K36me2']
    cols=lambda suffix:[m+'_'+suffix for m in marks]
    adjusted=x[cols('adj')]
    direct=np.log2((x[cols('IP')].to_numpy()+.25)/(x[cols('input')].to_numpy()+.25))
    np.testing.assert_allclose(direct,adjusted,atol=1.e-10)
    flags=adjusted>adjusted.median()
    selected=flags.all(axis=1)
    assert (w.loc[selected,['rest_higherK','rest_lowerK']]==0).all().all()
    assert (w.loc[~selected,['above_higherK','above_lowerK']]==0).all().all()
    print('Double upper',selected.sum(),'other',(~selected).sum())
    print(1./(w.select_dtypes('number')**2).sum(axis=0))
    print(pd.crosstab(flags.iloc[:,0],flags.iloc[:,1]))
    result=adjusted.assign(above_both=selected).reset_index()
    target=TAB/'k36_overlap_context.tsv'
    if target.exists():
        pd.testing.assert_frame_equal(read(target),result)
        print('Verified the entire earlier table.')
    else:
        write(result,target)


if __name__=='__main__':
    main()
