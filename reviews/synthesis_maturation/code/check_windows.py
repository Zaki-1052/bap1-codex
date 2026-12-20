# reviews/synthesis_maturation/code/check_windows.py
"""Rebuild the first table from distributed per-window profiles, no server access required."""
from pathlib import Path
import numpy as np
import pandas as pd
ROOT=Path(__file__).resolve().parents[1]/'results'
def main():
    profiles=pd.read_parquet(ROOT/'figure_windows.parquet')
    weights=pd.read_parquet(ROOT/'figure_weights.parquet')
    ids=pd.read_csv(ROOT/'figure_ids.tsv',sep='\t').set_index('assignment')
    expected=pd.read_csv(ROOT/'extended_levels.tsv',sep='\t').set_index(['assignment','arm','band'])
    assert len(weights)==weights.groupby(['assignment','row']).ngroups
    cols=['P7','P21','Granule','weeks7a','weeks7b','weeks79a','weeks79b']
    checks=[]
    for assignment,group in weights.groupby('assignment'):
        actual=dict(ids.loc[assignment])
        for arm,t in group.groupby('arm'):
            assert abs(t.applied.sum()-1.)<1.e-8
            for band,d in profiles.groupby('band'):
                x=t.merge(d,on='row',validate='one_to_one')
                assert len(x)==len(t)==expected.at[(assignment,arm,band),'n']
                for key in list(actual)+cols:
                    v=x[actual.get(key,key)].to_numpy()
                    value=np.average(v,weights=x.applied)
                    checks.append(abs(value-expected.at[(assignment,arm,band),key]))
    print(len(checks),'weighted means, largest absolute deviation',max(checks))
    assert len(checks)==528 and max(checks)<1e-7
if __name__=='__main__':main()
