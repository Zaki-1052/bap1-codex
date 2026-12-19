# investigations/local_rna/tile_balance.py
"""Contrast chromatin groups at RNA-independent context and leave-one-pair-out control RNA."""
from pathlib import Path
import numpy as np
import pandas as pd
from sklearn.linear_model import LogisticRegression
from sklearn.preprocessing import StandardScaler
from common import R,W,write
from summarize import contrast
from tile_summary import load,subsets,summarize,RES

DESIGNS=['fixed_context','add_chromatin','add_control_RNA']
METRICS=['frag','frag_logmean','frag_meanlog','core500_logmean','core1000_logmean',
         'flank_logmean','focal_log','focal500_log','focal_diff','outward_log','outward250_log',
         'outward_diff','plus_step','minus_step','host_frag_meanlog','anti_frag_meanlog',
         'anti_core1000_logmean','anti_focal_log','junction','junction_logmean']


def design(x,arr,idx,sf,split,spec,held):
    fixed=x[['gc','visible','masked_cg']].astype(float).copy()
    for key in ['n','any_tss','all_body','coding_body','island','repeats','repeats_bp','exon','cre_distance']:
        fixed['log_'+key]=np.log1p(x[key])
    fixed['screen']=x['screen'+split]
    fixed['ring_tested']=x.ring_tested.astype(float)
    fixed=pd.concat([fixed,pd.get_dummies(x.context,prefix='context',dtype=float)],axis=1)
    if spec!='fixed_context':
        for k in ['k4_c','ring_c','atac_c','ac_c','k27_c','ac12_c','k27_12_c']:
            fixed[k]=x[k]
    if spec=='add_control_RNA':
        ctrl=np.arange(0,14,2); ctrl=ctrl[ctrl!=held]
        for k in ['frag','core1000','flank','plus_frag','minus_frag','junction']:
            fixed['RNA_'+k]=np.log1p((arr[k][idx,:][:,ctrl]/sf[ctrl]).mean(axis=1))
    assert np.isfinite(fixed.to_numpy()).all()
    a=StandardScaler().fit_transform(fixed)
    return fixed,a


def run():
    allx,meta,arr,_,_,_=load()
    sf=meta.size_factor.to_numpy()
    sets=subsets(allx)
    summ=[];folds=[];balance=[];core_weights=[]
    for split in ['11','22']:
        for direction in ['gain','loss']:
            for label in ['distal','distal_outside_ring','distal_intergenic_2kb','distal_unique_intron']:
                for test,ref in [('both','neither'),('both','k4_alone'),('both','ring_alone')]:
                    if (label not in ['distal','distal_outside_ring'] and ref!='neither'):continue
                    if (split!='11' and ref!='neither'):continue
                    mask = allx[direction+split]&sets[label]&(allx['flag_'+test]|allx['flag_'+ref])
                    idx=np.flatnonzero(mask)
                    x=allx.iloc[idx]
                    y=x['flag_'+test].to_numpy()
                    if y.sum()<15 or (~y).sum()<15:continue
                    for spec in DESIGNS:
                        pair_vals=[]
                        for i in range(7):
                            if i==0 or spec=='add_control_RNA':
                                fixed,A=design(x,arr,idx,sf,split,spec,2*i)
                                model=LogisticRegression(C=10,max_iter=500,solver='lbfgs')
                                model.fit(A,y)
                                pr=model.predict_proba(A)[:,1]
                                w=np.where(y,1-pr,pr)
                            keys=dict(split=split,direction=direction,subset=label,contrast=test+'_minus_'+ref,design=spec,
                                      pair=i+1,n_test=int(y.sum()),n_ref=int((~y).sum()),
                                      ess_test=w[y].sum()**2/(w[y]@w[y]),ess_ref=w[~y].sum()**2/(w[~y]@w[~y]))
                            for j,key in enumerate(fixed.columns):
                                pre=A[y,j].mean()-A[~y,j].mean()
                                post=np.average(A[y,j],weights=w[y])-np.average(A[~y,j],weights=w[~y])
                                balance.append(dict(**keys,covariate=key,before=pre,after=post,scale='pooled_SD'))
                            for k in ['frag','core1000','flank','junction']:
                                held=arr[k][idx,2*i]/sf[2*i]
                                pre=held[y].mean()-held[~y].mean()
                                post=np.average(held[y],weights=w[y])-np.average(held[~y],weights=w[~y])
                                balance.append(dict(**keys,covariate='held_control_'+k,before=pre,after=post,scale='normalized_count'))
                            if label=='distal_outside_ring' and split=='11' and ref=='neither':
                                core_weights.append(pd.DataFrame(dict(id=idx,condition=direction,design=spec,pair=i+1,
                                                                     group=np.where(y,test,ref),weight=w)))
                            a=summarize(arr,idx[y],sf,w[y])
                            b=summarize(arr,idx[~y],sf,w[~y])
                            v={}
                            for group,r in [(test,a),(ref,b),(test+'_minus_'+ref,{k:a[k]-b[k] for k in a})]:
                                v[group]={}
                                for k in METRICS:
                                    vals=r[k][2*i:2*i+2]
                                    v[group][k]=vals
                                    folds.append(dict(**keys,group=group,metric=k,ctrl=vals[0],mut=vals[1],effect=vals[1]-vals[0]))
                            pair_vals.append(v)
                        keyset={k:keys[k] for k in ['split','direction','subset','contrast','design','n_test','n_ref']}
                        for group in [test,ref,test+'_minus_'+ref]:
                            for metric in METRICS:
                                v=np.concatenate([p[group][metric] for p in pair_vals])
                                summ.append(dict(**keyset,group=group,metric=metric,**contrast(v)))
                        print(split,direction,label,test,ref,spec,'n',int(y.sum()),int((~y).sum()),flush=True)
    write(pd.DataFrame(summ),RES/'tile_balanced_effects.tsv.gz',compression='gzip')
    write(pd.DataFrame(folds),RES/'tile_balanced_pairs.tsv.gz',compression='gzip')
    write(pd.DataFrame(balance),RES/'tile_balance_diagnostics.tsv.gz',compression='gzip')
    pd.concat(core_weights,ignore_index=True).to_parquet(RES/'tile_primary_weights.parquet',compression='zstd',index=False)


if __name__=='__main__':run()
