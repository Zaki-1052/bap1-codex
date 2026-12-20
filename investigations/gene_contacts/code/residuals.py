# investigations/gene_contacts/code/residuals.py
"""How much within-gene alignment remains after accounting for recorded states and responses?"""
import sys
from concurrent.futures import ThreadPoolExecutor
import subprocess
import numpy as np
import pandas as pd
from sklearn.preprocessing import StandardScaler
from sklearn.linear_model import Ridge
from sklearn.metrics import r2_score
from inputs import read,save,TARGET,TEMP,AUTOS
from strength import grid,masks,interval,contrast,COLUMNS
from similarity import load,counts,preferences

GENE=['log_length','log_tss','position','log_end','log_n','strand','nref_log','common_ratio']
EARLY=['P_T','P_H','P_T2','P_H2','P_TH']
ADULT=['C_T','C_H','C_T2','C_H2','C_TH']
RNA=['ar_tpm','ar_tpm2','cov_c','near_100_c','near_500_c']
DELTA=['ar_lfc','cov_d','near_100_d','near_500_d']
PC=['P13_ctrl','adult_ctrl']
PC_RESP=['P13_change','adult_change']
RNA_PATHS=['all','same','other','P13_other15','P13_same15','both_other15','both_other']


def features(frame,col,key,samples):
    t=frame[[f'T{k}' for k in samples]].mean(axis=1).to_numpy()
    h=frame[[f'H{k}' for k in samples]].mean(axis=1).to_numpy()
    for tag,z in zip(['T','H','T2','H2','TH'],[t,h,t*t,h*h,t*h],strict=True):
        col[key+'_'+tag]=z


def adjustments(d,z,group):
    z=z.copy()
    features(d,z,'P',range(4))
    if group!='all':
        # None of the adult controls supplying these covariates enter either DNA outcome.
        features(d,z,'C',[8,9] if group=='male' else [10,11])
    z['ar_tpm2']=z.ar_tpm**2
    hist=[k for k in z if k.startswith('c_')]
    response=[k for k in z if k.startswith('d_')]
    assert len(hist)==len(response)==10
    comp=GENE+EARLY
    core=comp+RNA+PC+hist
    q={'raw':[],'geometry':GENE,'P12':comp,'RNA_control':comp+RNA,
       'RNA_response':comp+RNA+DELTA,'reference':core,'plus_PC':core+PC_RESP,
       'plus_RNA':core+DELTA,'plus_marks':core+response,'all':core+DELTA+PC_RESP+response}
    if group!='all':
        q={key:q[key] for key in ['raw','reference','all']}
        q['DNA']=comp+ADULT
        q['reference_DNA']=core+ADULT
        q['all_DNA']=q['all']+ADULT
    return z,q


def responses(d,group):
    y=counts(d)
    cols=['T','F','H','M'] if group=='all' else ['T','F']
    x={}
    for k in cols:
        val=y[k][:,4:]-y[k][:,:4]
        if group=='all':
            x[k]=(val[:,:2]+val[:,2:])/2
        else:
            x[k]=val[:,:2] if group=='female' else val[:,2:]
    assert all(np.isfinite(v).all() for v in x.values())
    return x


def residuals(x,y,c):
    out=np.full_like(y,np.nan)
    # Equal weight for each distinct genomic bin in training. No gene has bins in two folds.
    for chrom in AUTOS:
        test=c==chrom
        u=x[~test]
        scaler=StandardScaler().fit(u)
        fit=Ridge(alpha=0.02*len(u),solver='cholesky').fit(scaler.transform(u),y[~test])
        out[test,:]=y[test]-fit.predict(scaler.transform(x[test]))
    assert np.isfinite(out).all()
    return out,r2_score(y,y-out,multioutput='raw_values')


def make_data(group):
    t,_=load('grid')
    d,pos=grid(t)
    z=read(TARGET/'states.parquet')
    assert z[['chrom','start','gene']].equals(d[['chrom','start','gene']])
    z,spec=adjustments(d,z,group)
    score=responses(d,group)
    whole=z[spec['all']].notna().all(axis=1).to_numpy()
    eligible=whole[pos].all(axis=1)
    print(group,'covered bins',whole.sum(),'triples',eligible.sum(),'genes',t.focal[eligible].nunique(),flush=True)
    y=np.column_stack(list(score.values()))
    labels=[k+str(j+1) for k in score for j in range(2)]
    out={}
    diagnostic=[]
    for name,x in spec.items():
        assert len(set(x))==len(x)
        if not x:
            arr=y[whole].copy()
            gains=np.full(y.shape[1],np.nan)
        else:
            arr,gains=residuals(z.loc[whole,x].to_numpy(float),y[whole],z.chrom.to_numpy()[whole])
        for j,col in enumerate(labels):
            vals=np.full(len(d),np.nan)
            vals[whole]=arr[:,j]
            out[name+'_'+col]=vals
            diagnostic.append([group,name,col,whole.sum(),gains[j],','.join(x)])
    res=pd.concat([d[['chrom','start','gene']],pd.DataFrame(out)],axis=1)
    save(res,f'adjusted_{group}.parquet')
    save(pd.DataFrame(diagnostic,columns=['donors','model','target','bins','q2','terms']),f'models_{group}.tsv')
    return t,pos,res,spec,score,eligible


def study(group):
    t,pos,res,spec,score,ok=make_data(group)
    c=masks(preferences(t,'ice_area'),False)
    output=[]
    for model in spec:
        z={k:res[[model+'_'+k+'1',model+'_'+k+'2']].to_numpy()[pos] for k in score}
        for key in RNA_PATHS:
            contrast(t,z,c[key]&ok,[model,key],output)
        print('tested',group,model,flush=True)
    out=pd.DataFrame(output,columns=COLUMNS).rename(columns={'population':'model'})
    save(out,f'residuals_{group}.tsv')
    print(out.query("target in ('T','F','F-T') and stat=='rho_gap' and group in ['all','other','P13_other15']").pivot(
        index='model',columns=['group','target'],values='value').round(3).to_string())


def task(group):
    subprocess.run([sys.executable,'-B','-u',__file__,group],check=True)


if __name__=='__main__':
    if len(sys.argv)==1:
        with ThreadPoolExecutor(3) as p:
            list(p.map(task,['all','female','male']))
    else:
        study(sys.argv[1])
