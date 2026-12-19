# investigations/nanopore/match_orientation.py
"""Match the exact 8-mer and composition at the same dyad across reference trajectories.

The match is recomputed after every chromosome omission. This is a diagnostic of strand
effects in published normal mice, not a comparison of Bap1 genotypes.
"""
import argparse
from collections import defaultdict
from time import monotonic
from scipy.stats import t as student
from data import np,pd,write,read,TAB,profiles,LABELS
from design import measurements,predictor,safe_ratio,MICE
from regions import SPLITS
import tails

MODELS=['unmatched','motif','other10','other5','self5']
INTERVALS={'reserved':list(range(5,20)),'all':list(range(1,20))}
COVARS=['A','B','TM','D1']
BASE=['T','M','H','fail','nocall','different','valid','minT','maxT']
Q=len(BASE)
YCOL=[f'{s}_{k}' for s in ['plus','minus'] for k in BASE]+['other_T','other_H']
CLASSES=['both','opposed','both_2','opposed_2','Astrong','TMstrong']
ARMS=['gain','loss']


def responses(mouse,other):
    """Fraction of H, M and T and denoising checks for plus and minus at a dyad, in percentage points."""
    observed=measurements(mouse)
    sub=observed[:,:,[0,1,2,5,6,7,4]].copy()
    sub[:,:,:6]*=100.
    lo=sub[:,:,0]*(1.-observed[:,:,5])
    hi=lo+sub[:,:,3]
    y=np.concatenate([sub,lo[:,:,None],hi[:,:,None]],axis=2).reshape(len(mouse),-1)
    other_levels=measurements(other)[:,:,[0,2]].mean(1)*100.
    values=np.column_stack([y,other_levels])
    assert values.shape[1]==len(YCOL)
    assert np.isfinite(values).all()
    return values


def stratum(code,y,method):
    if method in ['motif','unmatched']:return code.astype('i4')
    n=10 if method=='other10' else 20
    x=y[:,-2:] if method.startswith('other') else (y[:,[0,2]]+y[:,[Q,Q+2]])/2
    b=np.minimum(n-1,np.floor(np.round(x*n/100,10)).astype('i4'))
    assert b.min()>=0 and np.all(b[:,1]<=b[:,0])
    return code.astype('i4')+4096*(b[:,0]*n+b[:,1])


def by_class(x):
    a,t=x[:,0],x[:,2]
    direction=np.where(a<0,-1.,1.)
    for label,cut in [('',1),('_2',2)]:
        high=np.abs(a)>=cut
        yield 'both'+label, high&(direction*t>=.5*cut), direction
        yield 'opposed'+label, high&(direction*t<=-.5*cut), direction
    yield 'Astrong',np.abs(a)>=2,direction
    yield 'TMstrong',np.abs(t)>=1,np.where(t<0,-1.,1.)


def summarize_cells(summary,words,profile,method):
    """Collapse matched means over chemistry cells before fitting a strand-difference model by exact motif."""
    n=summary[:,:,0]
    weight=n if method=='unmatched' else np.repeat(n.min(axis=1,keepdims=True),2,axis=1)
    alpha=safe_ratio(weight,n)
    block=summary*alpha[:,:,None]
    # The design is constant within a motif irrespective of chemistry. Sum exactly over its levels.
    z=np.column_stack([np.bincount(words,weights=v,minlength=4096)
                       for v in block.reshape(len(words),-1).T]).reshape(4096,2,-1)
    if method!='unmatched':np.testing.assert_allclose(z[:,0,0],z[:,1,0],atol=1.e-8)
    x=predictor(profile,np.arange(4096),'strand')[:,[LABELS.index(k) for k in COVARS]]
    results=[]
    for a,arm in enumerate(ARMS):
        w=z[:,a,0]
        y=z[:,a,1:]
        totals=w.sum()
        assert totals>0
        result=dict(arm=arm,base_n=n[:,a].sum(),overlap_n=n[weight[:,a]>0,a].sum(),matched=totals,
                    effective=totals**2/np.sum(weight[:,a]*alpha[:,a]),strata=(weight[:,a]>0).sum(),
                    motifs=(w>0).sum())
        sign=y[:,:Q]-y[:,Q:2*Q]
        level=(y[:,:Q]+y[:,Q:2*Q])/2.
        result.update({'mean_'+k:v for k,v in zip(BASE,level.sum(0)/totals)})
        result.update({'mean_other_T':y[:,-2].sum()/totals,'mean_other_H':y[:,-1].sum()/totals})
        cov=(x*w[:,None]).T@x
        cross=x.T@sign
        assert np.linalg.cond(cov)<1.e4
        beta=np.linalg.solve(cov,cross)
        marginal=cross/np.diag(cov)[:,None]
        for model,coef in [('adjusted',beta),('marginal',marginal)]:
            for j,k in enumerate(COVARS):
                for m,measure in enumerate(BASE):
                    result[f'{model}_{k}_{measure}']=coef[j,m]
        for label,use,direction in by_class(x):
            assert label in CLASSES
            total=w[use].sum()
            if total<=0:raise ValueError(('empty contrast',label,arm,method))
            result[label+'_n']=total
            dy=direction[use]@sign[use]/total
            avg=level[use].sum(axis=0)/total
            hi,lo=avg+dy/2,avg-dy/2
            result[label+'_motifs']=(w[use]>0).sum()
            for m,measure in enumerate(BASE):
                result[f'{label}_{measure}']=dy[m]
                if measure in ['T','H','M','fail']:
                    result[f'{label}_{measure}_high']=hi[m]
                    result[f'{label}_{measure}_low']=lo[m]
            result[label+'_min_gap']=hi[7]-lo[8]
            result[label+'_max_gap']=hi[8]-lo[7]
            result[label+'_dA']=(w[use]*direction[use])@x[use,0]/total
            result[label+'_dTM']=(w[use]*direction[use])@x[use,2]/total
        results.append(result)
    return results


def match(codes,y,chrom,arm,method,omits,profile):
    """Compute per-cell counts and sums, deleting each chromosome in turn before calculating weights."""
    labels=stratum(codes,y,method)
    unique,inv=np.unique(labels,return_inverse=True)
    identity=inv*2+arm
    assert set(arm)=={0,1}
    count=2*len(unique)
    def totals(g,v):
        columns=[np.bincount(g,minlength=count)]
        columns.extend(np.bincount(g,weights=val,minlength=count) for val in v.T)
        return np.column_stack(columns).reshape(-1,2,len(YCOL)+1)
    raw=totals(identity,y)
    n0=raw[:,:,0].sum(axis=0)
    assert np.array_equal(n0,np.bincount(arm))
    for c in [0,*omits]:
        if c:
            omit=chrom==c
            matrix=raw-totals(identity[omit],y[omit])
        else:matrix=raw
        results=summarize_cells(matrix,unique%4096,profile,method)
        for row in results:
            row['omit']=c
            yield row


def run():
    d=tails.get()
    profile=profiles()
    out=[]
    for i,sample in enumerate(MICE):
        y=responses(d['mouse'][:,i],d['mouse'][:,1-i])
        for name,omits in INTERVALS.items():
            for k in SPLITS:
                start=monotonic()
                gain=d['groups']['gain',k]
                loss=d['groups']['loss',k]
                take=(gain|loss)&np.isin(d['chrom'],omits)
                a=loss[take].astype('i4')
                w=d['words'][take]
                obs=y[take]
                chrom=d['chrom'][take]
                for method in MODELS:
                    rows=match(w,obs,chrom,a,method,omits,profile)
                    out.extend(dict(panel=name,sample=sample,split=k,method=method,**row) for row in rows)
                print(sample,name,k,'sites',len(a),'records',len(out),'s',round(monotonic()-start,2),flush=True)
    write(pd.DataFrame(out),TAB/'balance_omissions.tsv.gz',float_format='%.12g')


def summarize():
    d=read(TAB/'balance_omissions.tsv.gz',dtype={'split':str})
    assert not d.duplicated(['panel','sample','split','method','arm','omit']).any()
    lab=['panel','sample','split','method','arm','omit']
    metrics=[k for k in d.columns if k not in lab]
    out=[]
    for (panel,method),part in d.groupby(['panel','method']):
        omits=INTERVALS[panel]
        n=len(omits)
        index=pd.MultiIndex.from_product([MICE,SPLITS,ARMS,[0,*omits]])
        x=part.set_index(['sample','split','arm','omit']).reindex(index)[metrics].to_numpy()
        assert np.isfinite(x).all()
        x=x.reshape(2,len(SPLITS),2,n+1,len(metrics))
        by_sample=np.concatenate([x,x.mean(0,keepdims=True)],axis=0)
        z=np.concatenate([by_sample,by_sample[:,:,0:1]-by_sample[:,:,1:2]],axis=2)
        # When the failed-call allocation is unrestricted, the minimum separation
        # combines the low endpoint in the gain arm and high endpoint in the loss arm.
        for tag in CLASSES:
            lower=metrics.index(tag+'_min_gap')
            upper=metrics.index(tag+'_max_gap')
            z[:,:,2,:,lower]=by_sample[:,:,0,:,lower]-by_sample[:,:,1,:,upper]
            z[:,:,2,:,upper]=by_sample[:,:,0,:,upper]-by_sample[:,:,1,:,lower]
        for i,sample in enumerate([*MICE,'mice']):
            for j,arm in enumerate([*ARMS,'gain_minus_loss']):
                block=z[i,:,j]
                mean=block.mean(0)
                omit=mean[1:]
                hw=student.ppf(.975,n-1)*np.sqrt((n-1.)/n*np.sum((omit-omit.mean(0))**2,axis=0))
                for k,label in enumerate(metrics):
                    out.append(dict(panel=panel,method=method,sample=sample,arm=arm,metric=label,value=mean[0,k],
                                    lo=mean[0,k]-hw[k],hi=mean[0,k]+hw[k],
                                    split_min=block[:,0,k].min(),split_max=block[:,0,k].max()))
    frame=pd.DataFrame(out)
    counts=frame.metric.isin(['base_n','overlap_n','matched','effective','strata','motifs'])|frame.metric.str.endswith(('_n','_motifs'))
    frame.loc[counts,['lo','hi']]=np.nan
    write(frame,TAB/'orientation_balance.tsv.gz',float_format='%.10g')
    key=['matched','mean_T','mean_H','mean_other_T','mean_other_H','adjusted_A_T','adjusted_TM_T',
         'marginal_A_T','marginal_TM_T','both_T','opposed_T','both_2_T','opposed_2_T','Astrong_T','Astrong_min_gap']
    show=frame[(frame.panel=='reserved')&frame['sample'].eq('mice')&frame.metric.isin(key)]
    print(show.pivot(index=['arm','method'],columns='metric',values='value')[key].round(3).to_string())


if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('mode',choices=['all','summary'])
    if parser.parse_args().mode=='all':run()
    summarize()
