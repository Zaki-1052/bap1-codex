# investigations/local_rna/ac_balance.py
"""Matched RNA comparison at windows with H3K27ac loss in both DNA trajectory directions."""
import numpy as np
import pandas as pd
from sklearn.linear_model import LogisticRegression
from common import write
from summarize import contrast
from tile_summary import load
from tile_balance import design
from tile_summary import summarize,RES

METRICS=['frag','frag_logmean','frag_meanlog','core1000_logmean','flank_logmean','focal_log',
         'outward_log','outward_diff','host_frag_meanlog','anti_frag_meanlog','junction_logmean']


def main():
    x,meta,arr,_,_,_=load()
    sf=meta.size_factor.to_numpy()
    out=[];support=[]
    for split in ['11','22']:
        for direction in ['gain','loss']:
            for subset,mask in [('all',np.ones(len(x),bool)),('distal_outside_ring',x.distal&~x.ring_tested)]:
                idx=np.flatnonzero(x[direction+split]&mask)
                y=x.flag_ac_loss.to_numpy()[idx]
                values={}
                for i in range(7):
                    f,A=design(x.iloc[idx],arr,idx,sf,split,'add_control_RNA',2*i)
                    model=LogisticRegression(C=10,max_iter=500,solver='lbfgs')
                    model.fit(A,y)
                    pr=model.predict_proba(A)[:,1]
                    w=np.where(y,1-pr,pr)
                    e1=w[y].sum()**2/(w[y]@w[y]);e2=w[~y].sum()**2/(w[~y]@w[~y])
                    p=np.average(A[y],axis=0,weights=w[y])-np.average(A[~y],axis=0,weights=w[~y])
                    held=arr['frag'][idx,2*i]/sf[2*i]
                    hd=np.average(held[y],weights=w[y])-np.average(held[~y],weights=w[~y])
                    support.append(dict(split=split,direction=direction,subset=subset,pair=i+1,ess_loss=e1,ess_no_loss=e2,
                        n_loss=int(y.sum()),n_no_loss=int((~y).sum()),max_abs_train_std_difference=np.max(np.abs(p)),
                        held_control_fragment_difference=hd))
                    val={a:summarize(arr,idx[y==key],sf,w[y==key]) for key,a in [(True,'ac_loss'),(False,'no_ac_loss')]}
                    val['ac_loss_minus_no_ac_loss']={k:val['ac_loss'][k]-val['no_ac_loss'][k] for k in METRICS}
                    for group,d in val.items():
                        for k in METRICS:
                            values.setdefault((group,k),[]).extend(d[k][2*i:2*i+2])
                for (group,k),v in values.items():
                    out.append(dict(split=split,direction=direction,subset=subset,group=group,metric=k,
                        n_loss=int(y.sum()),n_no_loss=int((~y).sum()),**contrast(np.array(v))))
    write(pd.DataFrame(out),RES/'ac_balanced_effects.tsv')
    write(pd.DataFrame(support),RES/'ac_balance_support.tsv')


if __name__=='__main__':main()
