# investigations/local_rna/tile_raw_balance.py
"""Sensitivity balancing raw as well as log control expression because held-out raw means differed."""
import numpy as np
import pandas as pd
from sklearn.preprocessing import StandardScaler
from sklearn.linear_model import LogisticRegression
from common import write
from summarize import contrast
from tile_summary import load,summarize,RES
from tile_balance import design

METRICS=['frag','frag_logmean','frag_meanlog','focal_log','outward_log','outward_diff','anti_frag_meanlog']


def main():
    x,meta,arr,_,_,_=load()
    sf=meta.size_factor.to_numpy()
    out=[];diag=[]
    for split in ['11','22']:
        for direction in ['gain','loss']:
            mask=x[direction+split]&x.distal&~x.ring_tested&(x.flag_both|x.flag_neither)
            idx=np.flatnonzero(mask)
            y=x.flag_both.to_numpy()[idx]
            val={}
            for p in range(7):
                held=2*p
                fixed,_=design(x.iloc[idx],arr,idx,sf,split,'add_control_RNA',held)
                ctrl=np.arange(0,14,2);ctrl=ctrl[ctrl!=held]
                for key in ['frag','core1000','flank','plus_frag','minus_frag','junction']:
                    fixed['raw_'+key]=(arr[key][idx,:][:,ctrl]/sf[ctrl]).mean(axis=1)
                X=StandardScaler().fit_transform(fixed)
                model=LogisticRegression(C=10,max_iter=1000,solver='lbfgs').fit(X,y)
                pr=model.predict_proba(X)[:,1]
                w=np.where(y,1-pr,pr)
                e1=w[y].sum()**2/(w[y]@w[y]);e2=w[~y].sum()**2/(w[~y]@w[~y])
                std=np.average(X[y],axis=0,weights=w[y])-np.average(X[~y],axis=0,weights=w[~y])
                v=arr['frag'][idx,held]/sf[held]
                diff=np.average(v[y],weights=w[y])-np.average(v[~y],weights=w[~y])
                diag.append(dict(split=split,direction=direction,pair=p+1,ess_both=e1,ess_neither=e2,
                     max_abs_train_std_diff=np.max(np.abs(std)),held_control_fragment_difference=diff))
                a=summarize(arr,idx[y],sf,w[y]);b=summarize(arr,idx[~y],sf,w[~y])
                for group,z in [('both',a),('neither',b),('both_minus_neither',{k:a[k]-b[k] for k in METRICS})]:
                    for key in METRICS:
                        val.setdefault((group,key),[]).extend(z[key][held:held+2])
            for (group,key),z in val.items():
                out.append(dict(split=split,direction=direction,group=group,metric=key,n_both=int(y.sum()),
                                n_neither=int((~y).sum()),**contrast(np.array(z))))
    write(pd.DataFrame(out),RES/'tile_raw_balanced_effects.tsv')
    write(pd.DataFrame(diag),RES/'tile_raw_balance_support.tsv')


if __name__=='__main__':main()
