# investigations/contacts/code/mirror_histones.py
"""Assess incremental value of early contact direction for adult histone responses."""
from common import *
from mirror import BANDS,file25,preference
from axes import benchmark,forecast_cv,PC,UK,K3
from rna_adjust import sets,HISTORY
from k36_context import CORE,DNA
from partner_covariance import pairs,summaries,standardize
import pyarrow as pa
pa.set_cpu_count(1);pa.set_io_thread_count(1)
MEASURES=['me3','ub','k36me2']
NAMES=[f'adult_{k}_half{h}' for k in MEASURES for h in [0,1]]

def summarize(d):
    chunks=[]
    for c,q in d.groupby('chrom',sort=False):
        with np.load(file25('P13','ice',c)) as h:
            assert h['samples'].tolist()==SAMPLES
            score=h['observed_expected'][:,:,:3].mean(axis=2)
        n=len(score)
        ix=q.start.to_numpy()//25000
        anchor=ix[:,None]
        keep=np.zeros(n,bool);keep[ix]=True
        marks=np.zeros((n,len(NAMES)));marks[ix]=q[NAMES]
        chunk={'index':q.index}
        # Nearby marks use exactly the two sides at each separation.
        valid=np.ones(len(q),bool)
        for gap in [1,2,3]:
            left=(ix-gap).clip(0,n-1);right=(ix+gap).clip(0,n-1)
            valid&=keep[left]&keep[right]&(ix-gap>=0)&(ix+gap<n)
            for j,key in enumerate(NAMES):
                chunk[f'{key}_flank{gap}']=.5*(marks[left,j]+marks[right,j])
        for tag,(a,b) in BANDS.items():
            off=np.arange(a,b+1)
            left=(anchor-off).clip(0,n-1);right=(anchor+off).clip(0,n-1)
            u=score[left,off-1];v=score[anchor,off-1]
            ok=(anchor-off>=0)&(anchor+off<n)&keep[left]&keep[right]&np.isfinite(u)&np.isfinite(v)
            count=ok.sum(axis=1)
            valid&=count>=len(off)*.5
            den=np.maximum(count,1.)
            weight=np.where(ok,preference(v,u),0.)
            chunk['n_'+tag]=count
            chunk['contrast_'+tag]=(weight**2).sum(axis=1)/den
            chunk['level_'+tag]=np.where(ok,(u+v)*.5,0.).sum(axis=1)/den
            shifted={}
            for label,h in [('near',10),('null',n//2)]:
                l=score[(left+h)%n,off-1];r=score[(anchor+h)%n,off-1]
                shifted[label]=np.where(ok&np.isfinite(l)&np.isfinite(r),preference(r,l),0.)
            for j,key in enumerate(NAMES):
                lo=marks[left,j];hi=marks[right,j]
                chunk[f'{key}_equal_{tag}']=np.where(ok,.5*(lo+hi),0.).sum(axis=1)/den
                for label,w in [('actual',weight),*shifted.items()]:
                    chunk[f'{key}_{label}_{tag}']=(.5*(hi-lo)*w).sum(axis=1)/den
        chunk['usable']=valid
        chunks.append(pd.DataFrame(chunk).set_index('index'))
        print(c,int(valid.sum()))
    context=pd.concat(chunks).sort_index()
    assert d.index.equals(context.index)
    return pd.concat([d,context],axis=1)

def fit(d):
    rn=sets(d)[0]['RNA_all']
    base=[f'{j}_{t}' for j in ['n','contrast','level'] for t in BANDS]
    m=[]; gains=[]
    x=d[d.usable].copy()
    for mark in MEASURES:
        current=f'adult_{mark}_response'
        avg=f'adult_{mark}_meanrank'
        features=[k for k in HISTORY if k not in [current,avg]]+CORE+[PC]+rn+DNA
        # No level or shift from the target mark in this list. The held-out target
        # and partner assays use disjoint libraries. A pooled level would couple them.
        assert not any(k.startswith(f'adult_{mark}_') for k in features)
        for h in [0,1]:
            target=f'adult_{mark}_half{h}'
            partner=f'adult_{mark}_half{1-h}'
            observed=[f'{partner}_equal_{tag}' for tag in BANDS]
            sides=[f'{partner}_flank{j}' for j in [1,2,3]]
            models={}
            comparisons=[]
            for key,fields in [('distance',base+observed),('local',base+observed+sides),
                                ('combined',base+observed+sides+features)]:
                models[key]=fields
                for label in ['actual','near','null']:
                    name=key+'_'+label
                    models[name]=fields+[f'{partner}_{label}_{tag}' for tag in BANDS]
                    comparisons.append((key,name))
            a,b=benchmark(x,{mark:target},models,comparisons)
            m.append(a.assign(test_half=h));gains.append(b.assign(test_half=h))
    res=pd.concat(gains)
    tsv(pd.concat(m),'mirror_histone_fit.tsv')
    tsv(res,'mirror_histone_gains.tsv')
    print(res[res.model2.str.endswith('actual')].round(5).to_string(index=False))
if __name__=='__main__':
    info()
    d=pd.read_parquet(CACHE/'context25.parquet',use_threads=False)
    fit(summarize(d))
