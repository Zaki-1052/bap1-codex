# investigations/polycomb/code/side_noncg_test.py
"""Evaluate CA and CAC against other non-CG contexts, limiting cohort and sequence assumptions."""
from side_noncg import OUTDIR,SAMPLES,KIND,METHODS
from side_evidence import *
from age_scores import broader
from age_interaction import weights as timing_weights
import argparse

CONTEXT={'CA':['CAC','CAother'],'CAC':['CAC'],'CAother':['CAother'],'CY':['CC','CTC','CTother'],'CTC':['CTC']}
SCOPES=['complete','no_pair1','within_gene','nonoverlap','normal','held','raw','z','b1','b2','rna','full_no_rna','full','full_K27','full_B2','k36_only','baseline','with_ub','with_ac','without_k36']
def combined_frames(source):
    data=[]
    for c in AUTO:
        f=OUTDIR/f'{source}_{c}.parquet'
        import json
        meta=json.loads(f.with_suffix('.json').read_text())
        assert meta['sha256']==hash_file(f)
        data.append(pd.read_parquet(f,use_threads=False))
    q=pd.concat(data,ignore_index=True)
    assert len(q)==31659 and q.id.is_unique
    return q

def sources(typ):
    if typ=='combined':
        yield 'combined',['ctrl','mut']
    else:
        for chem in METHODS:
            for label in ['all','common','independent']:
                ids=SAMPLES if label!='independent' else [SAMPLES[0],SAMPLES[3]]
                yield chem+'_'+label,ids

def cxt(d,method,ids):
    for context,bases in CONTEXT.items():
        n=sum(d[[f'{method}_{k}_{b}_n' for k in ids]].to_numpy() for b in bases)
        y=sum(d[[f'{method}_{k}_{b}_m' for k in ids]].to_numpy() for b in bases)
        assert np.all(y<=n+.00001) and y.min()>=-1e-5
        if not method.endswith('_all'):assert (n[:,[0]]==n).all()
        rates=np.divide(y*100,n,out=np.full_like(y,np.nan,dtype=float),where=n>0)
        yield context,rates,n

def side_eval(method,ids,context,region,z,scope,w,val,n,minimum):
    key=dict(source=method,context=context,region=region,scope=scope,min_n=minimum)
    eligible=n.min(axis=(1,2))>=minimum
    mask,b,support=paired_weights(z.landmark,w,eligible)
    base={**key,**support}
    chrom=z.chrom.to_numpy()[mask]
    if support['n']<50 or len(np.unique(chrom))<5:
        return dict(**base,reported=False),[]
    y=val[mask]
    assert np.isfinite(y).all()
    used=n[mask]
    fn=chromosome_draws(chrom)
    upper,lower=oriented(b,y)
    weighted=upper-lower
    point=weighted.sum(axis=0)
    boots=fn(weighted)/fn(b.sum(axis=1,keepdims=True))
    terms=effect(point,boots)
    # Count each region equally per assigned-site weight and use the assay's common positions where available.
    hi=upper.sum(axis=0);lo=lower.sum(axis=0)
    ctrl,mut=np.split(np.arange(len(ids)),2)
    detail=[{**key,'library':k,'n_window_sides':2*len(y),'n_cytosines':used[:,:,j].sum(),
              'median_cytosines':np.median(used[:,:,j]),'upper':hi[j],'lower':lo[j],'contrast':point[j]}
             for j,k in enumerate(ids)]
    return dict(**base,reported=True,**terms,min_coverage=used.min(),med_coverage=np.median(used),nchrom=len(np.unique(chrom)),
                  upper_change=hi[mut].mean()-hi[ctrl].mean(),lower_change=lo[mut].mean()-lo[ctrl].mean()),detail

def center_eval(method,ids,context,z,scope,w,val,n,minimum):
    use=n.min(axis=1)>=minimum
    eligible=w.sum(axis=1)>0
    mask=eligible&use
    key=dict(source=method,context=context,scope=scope,min_n=minimum)
    a=w[mask]
    mass=a.sum(axis=0)
    base=dict(**key,n0=eligible.sum(),n=mask.sum(),high_support=mass[0],low_support=mass[1])
    if mask.sum()<50 or mass.min()<=0 or z.chrom[mask].nunique()<5:return dict(**base,reported=False),[]
    h,l=(a/mass).T
    y=val[mask]
    assert np.isfinite(y).all()
    fn=chromosome_draws(z.chrom.to_numpy()[mask])
    contrast,boot=population_contrast(y,h,l,fn)
    terms=effect(contrast,boot)
    high=h@y;low=l@y
    ctrl,mut=np.split(np.arange(len(ids)),2)
    trace=[{**key,'library':k,'n_windows':len(y),'n_cytosines':n[mask,j].sum(),
            'median_cytosines':np.median(n[mask,j]),'upper':high[j],'lower':low[j],'contrast':contrast[j]} for j,k in enumerate(ids)]
    return dict(**base,reported=True,**terms,ess_high=1/(h@h),ess_low=1/(l@l),
           upper_change=high[mut].mean()-high[ctrl].mean(),lower_change=low[mut].mean()-low[ctrl].mean()),trace

def run(source,extra):
    d=combined_frames(source)
    sides=fixed_weights(extra)
    z=read(TAB/'side_measures.tsv.gz')
    x=broader()
    w=timing_weights(x)
    loc=d.set_index(['region','side','landmark'],verify_integrity=True)
    # Store only row indices in the model loop. No imputation across sites or samples.
    ix=pd.Series(np.arange(len(d)),index=loc.index)
    def ids(where,side,names):
        k=pd.MultiIndex.from_arrays([[where]*len(names),[side]*len(names),names])
        return ix.loc[k].to_numpy()
    lookup={r:np.column_stack([ids(r,s,z.landmark) for s in ['left','right']]) for r in ['inner','near','outer']}
    central=ids('local','both',x.landmark)
    answers=[];libs=[];gains=[];tlib=[]
    for method,samples in sources(source):
        print('measuring',method,flush=True)
        for curr,rates,n in cxt(d,method,samples):
            for (scope,r),a in sides.items():
                if scope not in SCOPES:continue
                if scope!='complete' and (r!='outer' or curr not in ('CAC','CA','CY')):continue
                if extra and scope in ['complete','within_gene','nonoverlap','held','normal','raw']:continue
                v=lookup[r]
                for cut in ([1,10,50] if scope=='complete' else [10]):
                    q,b=side_eval(method,samples,curr,r,z,scope,a,rates[v],n[v],cut)
                    answers.append(q);libs.extend(b)
            if extra:continue
            for (scope,rule),a in w.items():
                if scope!='primary' or rule not in ('base','RNA','balance_A','balance_B'):continue
                for cut in ([1,10] if rule=='base' else [10]):
                    q,b=center_eval(method,samples,curr,x,rule,a,rates[central],n[central],cut)
                    gains.append(q);tlib.extend(b)
    u=pd.DataFrame(answers)
    name=source+('_extra' if extra else '')
    write(u,TAB/f'side_noncg_{name}_effects.tsv')
    write(pd.DataFrame(libs),TAB/f'side_noncg_{name}_libraries.tsv.gz')
    if not extra:
        write(pd.DataFrame(gains),TAB/f'side_noncg_{name}_centers.tsv')
        write(pd.DataFrame(tlib),TAB/f'side_noncg_{name}_central_libraries.tsv.gz')
    select=u[(u.min_n==10)&(u.region=='outer')&u.context.isin(['CA','CAC','CY'])]
    if not extra:select=select[select.scope=='complete']
    print(select[['source','context','scope','n','support','estimate','unpaired_low','unpaired_high','chr_low','chr_high','upper_change','lower_change']].round(3).to_string(index=False))
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('source',choices=['combined','pilot'])
    p.add_argument('--extra',action='store_true')
    a=p.parse_args()
    run(a.source,a.extra)
