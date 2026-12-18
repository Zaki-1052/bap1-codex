# investigations/noncg/code/atac_integration.py
"""Assay changes in the primary analyst's exact ATAC element population."""
import os,sys,subprocess,argparse
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import pandas as pd
import h5py
import numpy as np
from pilot_extract import AUT,CACHE,OUT,TRACKS,sha256
from pilot_regions import LABELS,CODES,cumulate
from pair_sites import COMPS,shared,build,LOC,TAGS
from pilot_quantify import SIDS,METHODS
from measure import tracks,fetch

MAT=Path(os.environ['WORK'])/'retained/spatial'
BASE=Path(os.environ['RAW'])/'spatial'
SIGNALS=['atac','ac','ub']
CONTEXTS=['CAC','CA','CC','CTC']
SET={'CAC':[0],'CA':[0,1,2,3],'CC':[4],'CTC':[5]}
ZONES=['core','inner','flank','outer']

def meta():
    d=[]
    for assay in SIGNALS:
        path=MAT/f'{assay}.parquet'
        a=pd.read_parquet(path)
        with np.load(MAT/f'{assay}.npz') as f:
            assert np.array_equal(f['row'],a.row)
            rate=f['pp']
        # Core +/-200 and flank 501 to 2000 exactly match primary analyst.
        base=a[['chrom','row','direction','center','selected','isolated','tss_dist','cgi','wt_active_enh','protein_body','n_core','n_flank','Fold']].copy()
        base['assay']=assay
        for zone,j in [('core',0),('flank',2)]:
            for mark,k in [('mc',0),('hmc',1)]:
                y=rate[:,j,:,k]
                base[zone+'_'+mark]=y[:,12:16].mean(1)-y[:,8:12].mean(1)
        base=base[base.selected].reset_index(drop=True)
        assert base[['core_mc','core_hmc','flank_mc','flank_hmc']].notna().all().all()
        d.append(base)
    t=pd.concat(d,ignore_index=True)
    t['id']=np.arange(len(t))
    return t

def zonevals(a):
    return np.concatenate((a[:,:1],np.diff(a,axis=1)),axis=1)

def run(chrom):
    x=pd.read_parquet(BASE/'intervals.parquet')
    x=x[x.chrom==chrom]
    c=x.center.to_numpy()
    r=np.array([200,500,2000,5000],dtype=int)
    s=c[:,None]-r; e=c[:,None]+r+1
    b=np.unique(np.r_[s.ravel(),e.ravel(),0,np.iinfo('i4').max])
    ix=np.stack([b.searchsorted(s),b.searchsorted(e)])
    save={}
    with h5py.File(CACHE/f'{chrom}.h5','r') as h:
        for method in METHODS:
            arr=[]
            for sid in SIDS:
                g=h[method+'_'+sid]
                arr.append((g['p'][:],LOC[g['c'][:]],g['v'][:]))
            for j,(p,tag,v) in enumerate(arr):
                n,m=build(p,tag,v,b,ix)
                for k,y in [('n',zonevals(n)),('m',zonevals(m))]:save[f'{method}_s{j}_{k}']=y
            for i,j in COMPS:
                a,u,y=arr[i];p,v,z=arr[j]
                l,w=shared(a,p)
                assert (u[l]==v[w]).all()
                n,m=build(a[l],u[l],z[w].astype('f8')-y[l],b,ix)
                for k,y in [('n',zonevals(n)),('m',zonevals(m))]:save[f'{method}_p{i}{j}_{k}']=y
            del arr,l,w,a,u,y,p,v,z
    assert all((q>=0).all() for k,q in save.items() if k.endswith('_n'))
    np.savez_compressed(BASE/f'{chrom}.npz',id=x.id.to_numpy(),**save)
    print(chrom,len(x),'ok',flush=True)

def launch(chrom):subprocess.run([sys.executable,__file__,'--child',chrom],check=True)

def signals(t):
    gst=tracks().query("mark=='gst'").copy()
    dat=[]
    for assay in SIGNALS:
        h=t[t.assay==assay]
        region={}
        for zone,w in [('core','core'),('near','near'),('local','local')]:
            d=fetch(assay,w,columns=['row','chrom','center','start','end']+gst.track.to_list()).set_index('row').loc[h.row]
            assert (d.chrom.to_numpy()==h.chrom.to_numpy()).all() and (d.center.to_numpy()==h.center.to_numpy()).all()
            region[zone]=d[gst.track].to_numpy(dtype='f8')*(d.end-d.start).to_numpy()[:,None]
        a=np.stack([region['core']/401,(region['near']-region['core'])/600,(region['local']-region['near'])/3000],axis=1)
        assert np.min(a)>-1e-4
        dat.append(a.clip(min=0))
    return np.concatenate(dat,axis=0),gst.reset_index(drop=True)

def selections(t):
    for (assay,group),d in t.groupby(['assay','direction']):
        conds={'all':np.ones(len(d),dtype=bool),'isolated':d.isolated,'distal':(d.tss_dist>2000)&~d.cgi,'enhancer':d.wt_active_enh,
               'CpG_island':d.cgi,'proximal':d.tss_dist<=2000,'outside':~d.protein_body,
               'hcoreup_flankdown':(d.core_hmc>0)&(d.flank_hmc<0),'hcoredown_flankup':(d.core_hmc<0)&(d.flank_hmc>0),
               'hcoreup_mcoreup':(d.core_hmc>0)&(d.core_mc>0),'hcoredown_mcoredown':(d.core_hmc<0)&(d.core_mc<0)}
        for name,mask in conds.items():
            g=d.loc[mask]
            if len(g)>=30:
                yield dict(assay=assay,group=group,subset=name,n=len(g),core_mc=g.core_mc.mean(),core_hmc=g.core_hmc.mean(),flank_mc=g.flank_mc.mean(),flank_hmc=g.flank_hmc.mean()),g.id.to_numpy()

def combine(t):
    regions,gst=signals(t)
    gs=[]
    for rec,idx in selections(t):
        arr=regions[idx].mean(axis=0)
        for j,s in gst.iterrows():
            gs.append(dict(**rec,track=s.track,stage=s.stage,condition=s.condition,batch=s.batch,role=s.role,core=arr[0,j],inner=arr[1,j],flank=arr[2,j]))
    pd.DataFrame(gs).to_csv(OUT/'spatial_GST_libraries.tsv',sep='\t',index=False)
    # Retain individual library values for direct checking of group summaries in the selected regions.
    result=[]
    for method in METHODS:
        for name in ['s0','s1','s2','s3','p02','p03','p12','p13','p01','p23']:
            n=[];m=[];ids=[]
            for chrom in AUT:
                with np.load(BASE/f'{chrom}.npz') as f:
                    n.append(f[f'{method}_{name}_n']);m.append(f[f'{method}_{name}_m']);ids.append(f['id'])
            key=np.concatenate(ids)
            order=np.argsort(key)
            assert np.array_equal(key[order],t.id)
            n=np.concatenate(n)[order];m=np.concatenate(m)[order]
            for rec,idx in selections(t):
                for ctx,columns in SET.items():
                    a=n[idx][:,:,columns].sum(axis=2);b=m[idx][:,:,columns].sum(axis=2)
                    if name.startswith('s'): sid=SIDS[int(name[1])]
                    else:sid=SIDS[int(name[2])]+' minus '+SIDS[int(name[1])]
                    row=dict(**rec,method=method,context=ctx,code=name,contrast=sid,observed_both=int(((a[:,0]>0)&(a[:,2]>0)).sum()))
                    for j,zone in enumerate(ZONES):
                        total=a[:,j].sum()
                        row[zone+'_n']=total
                        row[zone+'_loci']=int((a[:,j]>0).sum())
                        row[zone]=100*b[:,j].sum()/total if total>0 else np.nan
                    result.append(row)
    s=pd.DataFrame(result)
    s.to_csv(OUT/'spatial_CH_libraries.tsv',sep='\t',index=False,float_format='%.9g',na_rep='NA')
    pairs=[]
    groupvars=['assay','group','subset','method','context','n']
    for keys,dat in s.groupby(groupvars):
        a=dat.set_index('code')[ZONES]
        change=a.loc[['s2','s3']].mean()-a.loc[['s0','s1']].mean()
        matched=a.loc[['p02','p03','p12','p13']].mean(skipna=False)
        for nm,z in [('available',change),('identical',matched)]:
            pairs.append(dict(**dict(zip(groupvars,keys)),design=nm,**z.to_dict(),flank_minus_core=z.flank-z.core))
    delta=pd.DataFrame(pairs)
    delta.to_csv(OUT/'spatial_CH_contrasts.tsv',sep='\t',index=False,float_format='%.9g',na_rep='NA')
    print(delta.query("assay=='atac' and group!='other' and subset=='all' and context in ['CAC','CC']").round(4).to_string(index=False))
    gb=pd.DataFrame(gs)
    dp=[]
    for keys,dat in gb.groupby(['assay','group','subset','n','stage']):
        for batch,g in [('primary',dat[dat.role=='primary']),*dat.groupby('batch')]:
            a=g.groupby('condition')[ZONES[:3]].mean()
            delta_log=np.log2((a.loc['mut']+.25)/(a.loc['ctrl']+.25))
            spatial=np.log2((g.core+.25)/(g.flank+.25))
            geo=spatial[g.condition=='mut'].mean()-spatial[g.condition=='ctrl'].mean()
            dp.append(dict(**dict(zip(['assay','group','subset','n','stage'],keys)),batch=batch,n_per_genotype=len(g)//2,
                           **delta_log.to_dict(),core_minus_flank_library=geo))
    a=pd.DataFrame(dp)
    a.to_csv(OUT/'spatial_GST_contrasts.tsv',sep='\t',index=False,float_format='%.9g')
    print(a.query("assay=='atac' and subset=='all' and group!='other'").round(4).to_string(index=False))

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--child',choices=AUT)
    p.add_argument('--workers',type=int,default=1)
    p.add_argument('--combine-only',action='store_true')
    args=p.parse_args()
    BASE.mkdir(exist_ok=True)
    if args.child:run(args.child)
    else:
        t=meta()
        print(t.groupby(['assay','direction']).size())
        if not args.combine_only:
            t.to_parquet(BASE/'intervals.parquet',index=False)
            with ThreadPoolExecutor(args.workers) as pool:list(pool.map(launch,AUT))
        else:assert t.equals(pd.read_parquet(BASE/'intervals.parquet'))
        combine(t)
