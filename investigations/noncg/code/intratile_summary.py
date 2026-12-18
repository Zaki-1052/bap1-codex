# investigations/noncg/code/intratile_summary.py
"""Replicate and chromosome sensitivity of the within-window motif test."""
from pathlib import Path
import itertools
import numpy as np
import pandas as pd
from scipy.stats import t
from pilot_regions import AUT,OUT,LABELS
from intratile import MOTIFS

INP=OUT/'intratile_moments'
KEYS=['tracks','width','score','subset','selector']

def coefficients(X,Y):
    # dimensions: chromosome, motif, motif or sample.
    a=np.concatenate([X.sum(0,keepdims=True),X.sum(0,keepdims=True)-X])
    b=np.concatenate([Y.sum(0,keepdims=True),Y.sum(0,keepdims=True)-Y])
    beta=np.linalg.pinv(a,rcond=1e-12,hermitian=True)@b
    np.testing.assert_allclose(a@beta,b,atol=1e-6,rtol=1e-6)
    return beta

def read_stats():
    tabs=pd.concat([pd.read_csv(INP/f'{chrom}.tsv',sep='\t') for chrom in AUT])
    tracks=pd.read_csv(OUT/'intratile_tracks.tsv',sep='\t',dtype={'batch':str})
    matrices=[]
    for chrom in AUT:
        with np.load(INP/f'{chrom}.npz') as f:matrices.append({key:f[key] for key in f.files})
    rec=[]
    for key,g in tabs.groupby(KEYS):
        names=tracks if key[0]=='all_assays' else tracks[tracks.mark=='gst']
        vals={}
        info=dict(zip(KEYS,key))
        for direction,label in [(-1,'low'),(1,'high')]:
            b=g[g.direction==direction]
            name,=b.key.unique()
            assert len(b)==19 and b.chr.nunique()==19
            xx=np.stack([z[name+'_xx'] for z in matrices])
            xy=np.stack([z[name+'_xy'] for z in matrices])
            assert xy.shape==(len(AUT),len(MOTIFS),len(names))
            vals[label]=coefficients(xx,xy)
            info['n_'+label]=b.n_tile.sum()
            info['n_candidate_'+label]=b.n_candidate.sum()
            info['segments_'+label]=b.n_segment.sum()
        for level,z in [('high',vals['high']),('low',vals['low']),('difference',vals['high']-vals['low'])]:
            for motif,coefs in list(zip(MOTIFS,z.transpose(1,0,2)))+[(f'CAC_minus_{k}',z[:,MOTIFS.index('CAC')]-z[:,MOTIFS.index(k)]) for k in ['CAG','CAA','CTC','CAT','CCC']]:
                if key[3]=='zero_CG' and motif=='CG':continue
                b=names[['stage','mark','track','condition','batch','replicate','role']].reset_index(drop=True)
                b=pd.concat([b,pd.DataFrame(coefs.T,columns=['estimate']+AUT)],axis=1).assign(**info,level=level,motif=motif)
                rec.append(b)
    return pd.concat(rec,ignore_index=True)

def perm_matrix(frame):
    # Cache the restricted assignment contrasts within assay and age strata.
    batches=frame.batch.unique()
    ids=np.arange(len(frame))
    blocks=[ids[frame.batch.to_numpy()==k] for k in batches]
    assert all(len(k)%2==0 for k in blocks)
    combos=[list(itertools.combinations(b,len(b)//2)) for b in blocks]
    allsets=np.array([sum(i,()) for i in itertools.product(*combos)])
    out=-np.ones((len(allsets),len(ids)))
    out[np.arange(len(allsets))[:,None],allsets]=1
    return out/(len(ids)/2)

def summaries(data):
    counts=['n_low','n_candidate_low','segments_low','n_high','n_candidate_high','segments_high']
    keys=KEYS+counts+['level','motif']
    ans=[]
    for (stage,mark),f in data.groupby(['stage','mark']):
        comparisons=[('primary',f[f.role=='primary'])]
        if mark=='gst' and stage=='adult':
            comparisons+=list(f.groupby('batch'))
        for batch,g in comparisons:
            meta=g[['track','batch','condition']].drop_duplicates().set_index('track')
            v=g.pivot(index=keys,columns='track',values='estimate')[meta.index]
            assert v.notna().all().all()
            # Columns of beta are motif coefficients, one for each signal library.
            y=v.to_numpy().T
            z=(meta.condition=='mut').to_numpy()
            X=np.column_stack([np.ones(len(z)),z,pd.get_dummies(meta.batch,drop_first=True,dtype=float).to_numpy()])
            iv=np.linalg.inv(X.T@X)
            b=iv@X.T@y
            df=len(z)-X.shape[1]
            diff=b[1]
            np.testing.assert_allclose(diff,y[z].mean(0)-y[~z].mean(0),rtol=1e-7,atol=1e-8)
            se=np.sqrt(((y-X@b)**2).sum(0)*iv[1,1]/df) if df>0 else np.full(len(diff),np.nan)
            half=se*t.ppf(.975,df) if df>0 else se
            perm=perm_matrix(meta)
            pv=(np.abs(perm@y)>=np.abs(diff)-1e-12).mean(0)
            g2=g.copy()
            g2[AUT]=g2[AUT].mul(np.where(g2.condition=='mut',1,-1)*2/len(meta),axis=0)
            jj=g2.groupby(keys)[AUT].sum().reindex(v.index).to_numpy()
            jack=np.sqrt(18*np.var(jj,axis=1))
            tab=v.index.to_frame(index=False).assign(stage=stage,mark=mark,batch=batch,n_per_genotype=len(z)//2,df=df,
                      estimate=diff,lo=diff-half,hi=diff+half,perm_p=pv,perm_N=len(perm),min_leave_chr=jj.min(1),
                      max_leave_chr=jj.max(1),jack_se=jack)
            ans.append(tab)
    return pd.concat(ans,ignore_index=True)

if __name__=='__main__':
    lib=read_stats()
    lib.drop(columns=AUT).to_csv(OUT/'intratile_library.tsv.gz',sep='\t',index=False,float_format='%.9g')
    s=summaries(lib)
    s.to_csv(OUT/'intratile_contrasts.tsv.gz',sep='\t',index=False,float_format='%.9g',na_rep='NA')
    t0=s.query('tracks=="all_assays" and width==200 and score=="ratio" and subset=="all" and selector=="emseq_CAother" and level=="difference" and batch=="primary"')
    print(t0.pivot_table(index='motif',columns=['stage','mark'],values='estimate').round(5).to_string())
    print(t0.query('mark=="gst" and stage=="adult"').round(6).to_string(index=False))
