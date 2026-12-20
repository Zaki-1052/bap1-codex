# reviews/synthesis_region_check/code/signs.py
"""Descriptive joint responses behind the male pilot EM upper tail."""
import numpy as np
import pandas as pd
from scipy.stats import t
from shared import ALL, panel, calculate, pilot_panel, emit

def prevalence(z,criterion):
    pos=criterion.astype(int)
    summary=pos.groupby(z.chrom).agg(['sum','size']).reindex(ALL,fill_value=0)
    other=(pos.sum()-summary['sum'])/(len(z)-summary['size'])
    return pos.sum(),pos.mean(),other.to_numpy()

def compare(x):
    extreme=x.emseq_CAC.rank(pct=True).gt(.99)
    assert extreme.sum()==857
    rows=[]
    for chem in ['share','H']:
        for cross in ['average','batch1','batch2','both']:
            fields={'average':['F'],'batch1':['F1'],'batch2':['F2'],'both':['F1','F2']}[cross]
            a=x[[k+'_T' for k in fields]].to_numpy()
            b=x[[k+'_'+chem for k in fields]].to_numpy()
            u=x[[k+'_M' for k in fields]].to_numpy()
            for label,f in [('T_up',(a>0)),('second_down',(b<0)),('T_up_second_down',(a>0)&(b<0)),
                            ('T_down_second_up',(a<0)&(b>0)),('M_up_second_down',(u>0)&(b<0))]:
                ok=pd.Series(f.all(axis=1),index=x.index)
                n1,p1,o1=prevalence(x.loc[extreme],ok[extreme])
                n0,p0,o0=prevalence(x.loc[~extreme],ok[~extreme])
                assert min(p0,p1)>0 and min(o0)>0 and min(o1)>0
                diff=p1-p0
                ratio=p1/p0
                half=lambda a:t.ppf(.975,18)*np.sqrt(18)*a.std()
                h=half(o1-o0)
                r=half(np.log(o1/o0))
                rows.append([chem,cross,label,n1,extreme.sum(),p1,n0,(~extreme).sum(),p0,diff,diff-h,diff+h,
                             ratio,ratio*np.exp(-r),ratio*np.exp(r)])
    return pd.DataFrame(rows,columns=['second','scope','signs','top_count','top_n','top_fraction','rest_count','rest_n',
                                      'rest_fraction','difference','diff_lo','diff_hi','ratio','ratio_lo','ratio_hi'])

if __name__=='__main__':
    u=calculate(panel())
    tab=compare(pilot_panel(u[u.valid]))
    print(tab.round(4).to_string(index=False))
    emit(tab,'signs.tsv')
