# investigations/nanopore/ace.py
"""A limited test in stranded ACE-seq maps. No simultaneous total modification is imputed."""
from time import monotonic
import argparse
from itertools import combinations
from collections import defaultdict
from data import np,pd,read,write,TAB,AUTO,profiles,LABELS
from design import Design,read_chrom,sites,predictor,safe_ratio,MICE,KEY
from regions import SETS,SPLITS
from ace_counts import ACE,load
from summarize import interval

ASSAYS=[*MICE,'mice',*ACE]
TYPES=['H','depth']
XCOLS=[*LABELS,'shifted_TM']
YCOLS=[k+'_'+assay for k in TYPES for assay in ASSAYS]
N=len(XCOLS)
MEASURES=['within_tile','same_dyad','same_4mer','same_6mer','same_8mer']
MAIN=['all','stable','gain','loss','gain_both','gain_ac_loss','loss_ac_loss']


def read_y(d,ace,idx):
    raw=d['mouse'][idx]
    depth=raw[:,:,:,:3].sum(axis=3,dtype='i4')
    ont=raw[:,:,:,0]/depth
    sample=ace[idx]
    joint=np.concatenate([ont,ont.mean(axis=1,keepdims=True),sample[:,:,:,0]/sample[:,:,:,1]],axis=1)
    cov=np.concatenate([depth,depth.mean(axis=1,keepdims=True),sample[:,:,:,1]],axis=1)
    assert np.isfinite(joint).all() and np.min(cov)>0
    return np.concatenate([joint*100,cov],axis=1).transpose(0,2,1)


def centered(z,w,group):
    """Remove the exact oriented flank-class mean inside each chromosome."""
    mass=np.bincount(group,weights=w)
    sums=np.column_stack([np.bincount(group,weights=w*field) for field in z.T])
    mean=safe_ratio(sums,mass[:,None])
    return z-mean[group]


def accumulate(typ,x,y,g,code):
    """The primary support uses only laboratory tiles contributing ≥2 eligible sites."""
    first=np.r_[0,np.flatnonzero(np.diff(g))+1]
    n=np.diff(np.r_[first,len(g)])
    assert np.min(n)>=2
    w=np.repeat(1./n,n)
    z=np.column_stack([x,y])
    if typ=='within_tile':
        centered_z=z-np.repeat(np.add.reduceat(z,first,axis=0)/n[:,None],n,axis=0)
    elif typ=='same_dyad':centered_z=z
    else:centered_z=centered(z,w,code)
    cov=(centered_z*w[:,None]).T@centered_z
    # Direct high vs low at the same dyad, with tile weights fixed at full shared coverage.
    favorable=np.sign(x[:,2])
    strong=np.abs(x[:,2])>=1.
    support=w*strong
    return dict(cov=cov,mean=w@z,sums=np.array([w.sum(),np.sum(strong),support.sum()]),
                strong=(support*favorable)@z)


def motifs(profile):
    # Use the published context words as labels rather than relying on the integer encoding.
    words=profile[0]
    code={}
    for j,label in [(2,'same_4mer'),(1,'same_6mer'),(0,'same_8mer')]:
        s=[v[j:8-j] for v in words]
        _,classes=np.unique(s,return_inverse=True)
        assert len(np.unique(classes))==4**(6-2*j)
        code[label]=classes
    return code


def accumulate_all():
    prof=profiles()
    known=motifs(prof)
    index=[]
    stats=[]
    for c in AUTO:
        t=monotonic()
        d=read_chrom(c)
        calls=np.stack([load(c,k)[d['index']] for k in ACE],axis=1)
        mincov=calls[:,:,:,1].min(axis=(1,2))
        for cutoff in [5,1]:
            eligible=sites(d,(d['minimum']>=5)&(mincov>=cutoff))
            for group,key in SETS:
                if group not in MAIN or (cutoff==1 and group!='all'):continue
                idx=np.flatnonzero(eligible&d['groups'][group,key][d['region']])
                if len(idx)==0:continue
                words=d['words'][idx]
                g=d['region'][idx]
                strands=read_y(d,calls,idx)
                for kind in ['dyad','strand']:
                    x=np.column_stack([predictor(prof,words,kind),predictor(prof,d['shift'][idx],kind)[:,2]])
                    if kind=='dyad':
                        y=strands.mean(axis=1)
                        methods=['within_tile']
                    else:
                        y=strands[:,0]-strands[:,1]
                        methods=MEASURES[1:] if group=='all' else ['same_dyad']
                    for typ in methods:
                        code=known[typ][words] if typ in known else None
                        result=accumulate(typ,x,y,g,code)
                        index.append(dict(chrom=c,cutoff=cutoff,group=group,split=key,method=typ,dyads=len(g),
                                          tiles=int(round(result['sums'][0]))))
                        stats.append(result)
        print(c,len(index),round(monotonic()-t,1),flush=True)
        del d,calls
    write(pd.DataFrame(index),TAB/'ace_index.tsv')
    np.savez_compressed(TAB/'ace_moments.npz',columns=XCOLS+YCOLS,
                        **{k:np.stack([z[k] for z in stats]) for k in stats[0]})


def summarize():
    m=read(TAB/'ace_index.tsv',dtype={'split':str})
    with np.load(TAB/'ace_moments.npz') as f:
        assert f['columns'].tolist()==XCOLS+YCOLS
        a={k:f[k] for k in f if k!='columns'}
        assert all(len(z)==len(m) for z in a.values())
    out=[]
    corr=[]
    for (method,group,cut),part in m.groupby(['method','group','cutoff']):
        keys=sorted(part.split.unique())
        assert keys in [['00'],SPLITS]
        order=pd.MultiIndex.from_product([keys,AUTO])
        ix=part.set_index(['split','chrom']).index.get_indexer(order)
        assert (ix>=0).all()
        rows=part.index.to_numpy()[ix]
        def omitted(z):
            value=z[rows].reshape(len(keys),19,*z.shape[1:])
            full=value.sum(axis=1,keepdims=True)
            return np.concatenate([full,full-value],axis=1)
        sizes={q:omitted(m[q].to_numpy())[:,0] for q in ['tiles','dyads']}
        vals={k:omitted(arr) for k,arr in a.items()}
        gram=vals['cov']
        info=dict(group=group,cutoff=cut,method=method,
                  **{label+'_min':int(z.min()) for label,z in sizes.items()},
                  **{label+'_max':int(z.max()) for label,z in sizes.items()})
        predictions={}
        if method in MEASURES[:2]:
            predictions['mean']=vals['mean'][...,N:]/vals['sums'][...,0,None]
        if method=='same_dyad':
            predictions['strong_TM']=vals['strong'][...,N:]/vals['sums'][...,2,None]
        models={}
        if method in MEASURES[:2]:
            controls=['A','B','D1']+(['gc','extra_cg'] if method=='within_tile' else [])
            for label in ['TM','A','E1','shifted_TM']:
                models['marginal_'+label]=[label]
            models['common']=['TM',*controls]
            models['formation']=['E1',*controls]
            models['titration']=['E1','E2',*controls]
        elif method=='same_4mer':
            models['common']=['TM','A','B','D1']
        elif method=='same_6mer':
            models['common']=['A','B']
        for model,cols in models.items():
            col=[XCOLS.index(v) for v in cols]
            cov=gram[...,col,:][...,:,col]
            rhs=gram[...,col,N:]
            assert np.max(np.linalg.cond(cov))<1.e5
            b=np.linalg.solve(cov,rhs)
            for j,label in enumerate(cols):
                if label not in ['A','B','TM','D1','E1','E2','shifted_TM']:continue
                predictions[model if len(cols)==1 else model+'_'+label]=b[...,j,:]
        for name,y in predictions.items():
            y=y.reshape(*y.shape[:-1],len(TYPES),len(ASSAYS))
            contrasts=[('WTminusTKO','WT.ESC','TetTKO.ESC'),('neuron_minus_ont','WT.Neuron','mice')]
            diffs=[y[...,ASSAYS.index(k1)]-y[...,ASSAYS.index(k2)] for _,k1,k2 in contrasts]
            z=np.concatenate([y,np.stack(diffs,axis=-1)],axis=-1)
            measures=interval(z)
            for j,channel in enumerate(TYPES):
                for i,sample in enumerate(ASSAYS+[key for key,_,_ in contrasts]):
                    out.append(dict(**info,estimand=name,channel=channel,sample=sample,
                                    **{k:arr[j,i] for k,arr in measures.items()}))
        if method in ['same_4mer','same_6mer','same_8mer']:
            for x,y in combinations(ASSAYS,2):
                i=N+ASSAYS.index(x)
                j=N+ASSAYS.index(y)
                r=gram[...,i,j]/np.sqrt(gram[...,i,i]*gram[...,j,j])
                c=gram[...,i,j]/vals['sums'][...,0]
                for label,b in [('correlation',r),('covariance_pp2',c)]:
                    corr.append(dict(**info,a=x,b=y,measure=label,**interval(b)))
    result=pd.DataFrame(out)
    write(result,TAB/'ace_comparison.tsv.gz',float_format='%.10g')
    write(pd.DataFrame(corr),TAB/'ace_correlation.tsv',float_format='%.10g')
    q=result[(result.cutoff==5)&(result.group=='all')&(result.channel=='H')]
    print(q.pivot(index=['method','estimand'],columns='sample',values='value').round(4).to_string())


if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('mode',choices=['all','summary'])
    if ap.parse_args().mode=='all':accumulate_all()
    summarize()
