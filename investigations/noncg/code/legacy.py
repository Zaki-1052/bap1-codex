# investigations/noncg/code/legacy.py
"""Independently reconstruct Section 62 signal and nested OLS, then add measured non-CG."""
import os,sys,hashlib
import numpy as np
import pandas as pd
import pyBigWig
from pathlib import Path
from pilot_extract import AUT,ROOT,OUT,sha256
from panel_features import get_prior,TABLES
from pilot_quantify import read_core,row_sum,rate
from heldout import crossfit_ols,stats

HIST={'k27me3':'H3K27me3','k27ac':'H3K27ac','k119ub':'H2AK119ub','atac':'ATAC','k4me3':'H3K4me3','k36me3':'H3K36me3','k27me1':'H3K27me1'}
TRACKS={'mecp2':'MeCP2','cg_mc':'CG_mc','cg_hmc':'CG_hmc',**HIST}
OLD=Path(os.environ['RAW'])/'legacy'
def signal_path(label,group):
    p=ROOT/'sdsc/bigwigs'
    stem=TRACKS[label]
    if label.startswith('cg_'):
        return p/'methylation/merged'/f'{stem}_{group}.bw'
    suffix=group if label=='atac' else group.capitalize()
    return p/f'{stem}{suffix}.bw'

def integrate(a,left,right):
    start=a[:,0]
    end=a[:,1]
    assert np.all(start<end)
    if not np.all(start[1:]>=end[:-1]):
        raise ValueError(f'Overlapping source intervals {a[np.flatnonzero(start[1:]<end[:-1])[:4]]}')
    val=a[:,2]
    prefix=np.r_[0,np.cumsum((end-start)*val,dtype=np.float64)]
    def F(x):
        idx=start.searchsorted(x,'left')-1
        return prefix[idx.clip(min=0)]+np.where(idx<0,0,(np.minimum(x,end[idx])-start[idx])*val[idx])
    return (F(right)-F(left))/(right-left)

def extract(g,k,condition):
    name=f'{k}_{condition}'
    path=signal_path(k,condition)
    dest=OLD/f'{name}.npz'
    summary=[]
    if dest.exists():
        with np.load(dest) as f:
            assert str(f['digest'])==sha256(path)
            assert np.array_equal(f['start'],g.start)
            assert np.array_equal(f['end'],g.end)
            return f['y'],pd.read_csv(OLD/f'{name}.tsv',sep='\t')
    digest=sha256(path)
    out=np.full(len(g),np.nan)
    with pyBigWig.open(str(path)) as b:
        for chrom,idx in g.groupby('chr').groups.items():
            starts=g.start.to_numpy()[idx]
            ends=g.end.to_numpy()[idx]
            if chrom not in b.chroms():
                raise ValueError((path,chrom))
            arr=np.asarray(b.intervals(chrom))
            y=integrate(arr,starts,ends)
            out[idx]=y
            expected=[]
            for i in np.random.default_rng(102).integers(0,len(y),size=5):
                q=b.intervals(chrom,int(starts[i]),int(ends[i])) or []
                check=sum((min(r,ends[i])-max(l,starts[i]))*v for l,r,v in q)/(ends[i]-starts[i])
                expected.append(abs(check-y[i]))
            assert max(expected)<1e-5
            summary.append(dict(label=name,path=str(path),sha256=digest,chrom=chrom,n_intervals=len(arr),
                                 bp_measured=int((arr[:,1]-arr[:,0]).sum()),size=b.chroms(chrom),n_queries=len(idx),
                                 mean=np.mean(y),max_error=max(expected)))
    assert np.isfinite(out).all() and out.min()>=-1e-7
    out[out<1e-11]=0
    np.savez_compressed(dest,y=out,digest=digest,start=g.start.to_numpy(),end=g.end.to_numpy())
    table=pd.DataFrame(summary)
    table.to_csv(OLD/f'{name}.tsv',sep='\t',index=False)
    return out,table

def fit_legacy(g):
    z=[]
    hist=[k+'_log' for k in HIST]
    dg=[k+'_lfc' for k in HIST]
    bind={'CG':['cg_mc_log','cg_hmc_log'],'chrom':hist,'both':hist+['cg_mc_log','cg_hmc_log']}
    diff={'CG':['cg_mc_lfc'],'chrom':dg,'both':dg+['cg_mc_lfc','cg_hmc_lfc']}
    for kind,outcome,design in [('binding','mecp2_log',bind),('change','prior_Fold',diff)]:
        y=g[outcome].to_numpy('f8')
        for name,predictors in design.items():
            x=np.c_[np.ones(len(g)),g[predictors].to_numpy('f8')]
            b=np.linalg.lstsq(x,y,rcond=None)[0]
            est=1-np.sum((y-x@b)**2)/np.sum((y-y.mean())**2)
            z.append(dict(kind=kind,model=name,n=len(g),R2=est,predictors=' '.join(predictors)))
    old=[]
    # Old file contains a wrapped final column. Read only lines beginning with its two model types.
    for line in (TABLES/'62_model_comparison_summary.tsv').read_text().splitlines():
        parts=line.split('\t')
        if parts[0] in ['Binding level','Differential']:
            old.append((parts[0],parts[1],int(parts[2]),float(parts[3])))
    assert len(old)==6
    tab=pd.DataFrame(z)
    assert [r[:2] for r in old]==[(k,m) for k in ['Binding level','Differential'] for m in ['CG only','Chromatin only','Full (CG + Chromatin)']]
    assert [r[2] for r in old]==tab.n.to_list()
    tab['archived_R2']=[r[3] for r in old]
    tab['R2_difference']=tab.R2-tab.archived_R2
    tab.to_csv(OUT/'legacy_reproduction.tsv',sep='\t',index=False)
    print(tab.to_string(index=False))
    return diff

def extend(g,diff):
    from pilot_regions import WORK
    from pilot_quantify import TRACKS
    h=pd.read_csv(OUT/'pilot_regions.tsv.gz',sep='\t',low_memory=False)
    h=h[(h.feature=='GST401')&~h.cre].reset_index(drop=True)
    t=h[['chr','start','end','row','Fold']].merge(g,how='left',on=['chr','start','end'],validate='one_to_one')
    assert np.allclose(t.Fold,t.prior_Fold)
    t['fold5']=(t.chr.str.removeprefix('chr').astype(int)-1)%5
    t['chrom']=t.chr.str.removeprefix('chr').astype(int)
    n,m=read_core(h.row)
    import h5py
    matrices={}
    for zone in ['adjacent1','near1to5','local5to20']:
        xx=np.zeros_like(n);yy=np.zeros_like(m)
        for chrn in AUT:
            idx=np.flatnonzero(h.chr==chrn)
            with h5py.File(WORK/f'{chrn}.h5','r') as f:
                ii=np.flatnonzero(np.isin(f['row'][:],h.row.to_numpy()[idx]))
                assert np.array_equal(f['row'][:][ii],h.row.to_numpy()[idx])
                for j,name in enumerate(TRACKS):
                    xx[idx,j]=f[f'{name}/n/{zone}'][:][ii]
                    yy[idx,j]=f[f'{name}/m/{zone}'][:][ii]
        matrices[zone]=(xx,yy)
    matrices.update(core=(n,m),central2k=(n+matrices['adjacent1'][0],m+matrices['adjacent1'][1]),
                    local10k=(n+matrices['adjacent1'][0]+matrices['near1to5'][0],m+matrices['adjacent1'][1]+matrices['near1to5'][1]))
    rs=[];gs=[]
    for method,j in [('emseq',0),('wgbs',4)]:
        for zone,(a,b) in matrices.items():
            for ctx in ['CA','CAC','CTC','CC']:
                x=row_sum(a[:,j:j+4],ctx);y=row_sum(b[:,j:j+4],ctx)
                r=rate(x,y)
                t[ctx+'_diff']=r[:,2:].mean(1)-r[:,:2].mean(1)
                t[ctx+'_mid']=r.mean(1)
            for comparison in ['CA','joint']:
                extra=['CA'] if comparison=='CA' else ['CA','CAC','CC','CTC']
                spec=diff.copy()
                pairs=[]
                for k in extra:
                    spec[k]=[k+'_diff']
                    spec['both_'+k]=spec['both']+[k+'_diff']
                    spec['both_'+k+'_level']=spec['both']+[k+'_mid']
                    spec['both_'+k+'_level_diff']=spec['both']+[k+'_mid',k+'_diff']
                    pairs += [('both','both_'+k),('both','both_'+k+'_level_diff'),('both_'+k+'_level','both_'+k+'_level_diff')]
                sub=t.dropna(subset=[k+'_'+v for k in extra for v in ['mid','diff']])
                y,pred=crossfit_ols(sub,spec,'Fold')
                meta=dict(method=method,zone=zone,comparison=comparison)
                r,gains=stats(y,pred,sub,pairs,meta)
                rs+=r;gs+=gains
            print(method,zone,len(sub),flush=True)
    pd.DataFrame(rs).to_csv(OUT/'legacy_heldout.tsv',sep='\t',index=False,na_rep='NA')
    pd.DataFrame(gs).to_csv(OUT/'legacy_added.tsv',sep='\t',index=False)

if __name__=='__main__':
    OLD.mkdir(exist_ok=True)
    g=get_prior()
    g=g[g.chr.isin(AUT+['chrX','chrY'])].reset_index(drop=True)
    assert len(g)==202574
    records=[];shifts=[]
    for k in TRACKS:
        for condition in ['ctrl','mut']:
            g[k+'_'+condition],prov=extract(g,k,condition)
            records.append(prov)
        a,b=g[k+'_ctrl'].to_numpy(),g[k+'_mut'].to_numpy()
        combined=np.r_[a[a>0],b[b>0]]
        pseudo=max(1e-6,np.quantile(combined,.05))
        pc=max(1e-6,np.quantile(a[a>0],.05))
        g[k+'_lfc']=np.log2((b+pseudo)/(a+pseudo))
        g[k+'_log']=np.log2(a+pc)
        shifts.append(dict(mark=k,pseudo_log=pc,pseudo_lfc=pseudo,n_ctrl=sum(a>0),n_mut=sum(b>0)))
        print(k,shifts[-1],flush=True)
    print('section 56 mCG difference absolute residuals',np.quantile(np.abs(g.cg_mc_lfc-g.cg_mc_log2fc),[0,.5,.9,.95,.99,1]))
    pd.DataFrame(shifts).to_csv(OUT/'legacy_constants.tsv',sep='\t',index=False)
    pd.concat(records).to_csv(OUT/'legacy_bw_qc.tsv',sep='\t',index=False)
    g.to_parquet(OLD/'signals.parquet',index=False,compression='zstd')
    models=fit_legacy(g)
    extend(g,models)
