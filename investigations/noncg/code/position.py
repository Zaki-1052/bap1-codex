# investigations/noncg/code/position.py
"""Peak-independent, reference-position test of local relationships to GST signal."""
from pathlib import Path
import sys,os,subprocess,argparse
from concurrent.futures import ThreadPoolExecutor
import numpy as np
import pandas as pd
import h5py
from measure import blacklists,get_signal,tracks,qc_samples,load_cg,LENGTHS
from pilot_regions import CODES,LABELS,AUT,OUT,CACHE
from pilot_quantify import METHODS,SIDS
from pair_sites import shared,COMPS

WORK=Path(os.environ['RAW'])/'position'
DIST=[0,1,2,3,4,5,6,8,10,12,15,20,30,40,60,100,150,200]
CONTEXT=['CAC','CAA','CAG','CAT','CTC','CC','otherCT','mCG','hCG','modCG']
KEY=np.full(17,255,np.uint8)
for k,c in zip(CODES,LABELS):
    label='CC' if c.startswith('CC') else ('otherCT' if c.startswith('CT') and c!='CTC' else c)
    KEY[k]=CONTEXT.index(label)

def read_signals(chrom):
    attr=tracks()
    sig={}
    for stage,mark in [('adult','gst'),('adult','ub'),('adult','ac'),('adult','atac'),('P12','gst'),('P13','gst')]:
        sel=attr[(attr.stage==stage)&(attr.mark==mark)]
        primary=sel[sel.role=='primary']
        sets={f'{stage}_{mark}':primary}
        if (stage,mark)==('adult','gst'):
            sets.update({f'{stage}_{mark}_{batch}':t for batch,t in sel.groupby('batch')})
        for name,tab in sets.items():
            values=[]
            for cond in ['ctrl','mut']:
                n=0
                for track in tab.loc[tab.condition==cond,'track']:
                    v=get_signal(chrom,track)
                    if n==0: total=v.astype('f8')
                    else: total+=v
                    n+=1
                assert n>0
                values.append(total/n)
            x,y=values
            sig[name]=np.log2((y+.25)/(x+.25)).astype('f4')
            if name=='adult_gst':
                sig[name+'_raw']=(y-x).astype('f4')
                sig[name+'_highpc']=np.log2((y+1)/(x+1)).astype('f4')
    return sig

def profile(chrom,method,comp,p,c,x,sig,unusable,cpg):
    # Keep only single-site contrasts between samples with actual data at that position.
    # Positive and negative contributions are weighted by the absolute magnitude of the difference.
    good=(c<255)&(np.abs(x)>1e-6)
    pp=p[good]
    keep=~unusable[pp//50]
    p=pp[keep]
    x=x[good][keep].astype('f8')
    c=c[good][keep]
    b=p//50
    assert b.min()>=max(DIST) and b.max()+max(DIST)<len(unusable)
    no_cg=np.zeros(len(b),dtype=bool)
    if method in METHODS:
        # Exclude reference CG dyads touching a +/-200 bp window, regardless of measured depth.
        no_cg=cpg.searchsorted(p+201)==cpg.searchsorted(p-201)
    groups=4*c.astype('i4')+2*no_cg.astype('i4')+(x>0)
    wt=np.abs(x)
    nb=4*len(CONTEXT)
    counts=np.bincount(groups,minlength=nb)
    mass=np.bincount(groups,weights=wt,minlength=nb)
    valid=np.flatnonzero(counts)
    records=[]
    for label,y in sig.items():
        for lag in DIST:
            val=y[b].astype('f8') if lag==0 else .5*(y[b-lag].astype('f8')+y[b+lag])
            s=np.bincount(groups,weights=wt*val,minlength=nb)
            if lag in (0,10) and label=='adult_gst':
                for h in valid:
                    j=(groups==h)
                    z=sum(y[b[j]-lag].astype('f8')*wt[j])+sum(y[b[j]+lag].astype('f8')*wt[j])
                    assert np.isclose(z/2,s[h],rtol=1e-7,atol=1e-5)
            records.extend((chrom,method,comp,label,lag*50,CONTEXT[h//4],'noCG401' if h%4>=2 else 'other','positive' if h%2 else 'negative',counts[h],mass[h],s[h]) for h in valid)
    return pd.DataFrame(records,columns=['chr','method','comparison','signal','distance','context','local','sign','n','mass','weighted_signal'])

def run(chrom):
    sig=read_signals(chrom)
    unusable=np.zeros(len(sig['adult_gst']),dtype=bool)
    pad=max(DIST)
    unusable[:pad]=True
    unusable[-pad-1:]=True
    for d in blacklists().values():
        for row in d.loc[d.chrom==chrom].itertuples():
            unusable[max(0,row.start//50-pad):(row.end+49)//50+pad]=True
    cpg,cg=load_cg(chrom)
    meta=qc_samples()
    sel=(meta.stage=='adult')
    ci=(sel&(meta.condition=='control')).to_numpy()
    mi=(sel&(meta.condition=='mutant')).to_numpy()
    assert ci.sum()==4 and mi.sum()==4
    common=np.isfinite(cg[:,ci|mi,:]).all(axis=(1,2))
    delta=(cg[:,mi,:].mean(1)-cg[:,ci,:].mean(1))[common]
    rows=[]
    # For evoC use all complete adult sites as a local comparator at physically separate positions.
    for label,z in zip(['mCG','hCG','modCG'],[delta[:,0],delta[:,1],delta.sum(1)]):
        rows.append(profile(chrom,'evoC','all',cpg[common],np.full(len(z),CONTEXT.index(label),np.uint8),z,
                            {k:v for k,v in sig.items() if k in ['adult_gst','adult_ub','P12_gst','P13_gst','adult_ac']},unusable,cpg))
    del cg,delta
    with h5py.File(CACHE/f'{chrom}.h5','r') as f:
        for method in METHODS:
            mats=[]
            for sid in SIDS:
                g=f[method+'_'+sid]
                mats.append((g['p'][:],KEY[g['c'][:]],g['v'][:]))
            for i,j in COMPS:
                pa,ca,va=mats[i]
                pb,cb,vb=mats[j]
                ia,ib=shared(pa,pb)
                assert np.array_equal(ca[ia],cb[ib])
                ss=sig if i<2<=j else {'adult_gst':sig['adult_gst']}
                rows.append(profile(chrom,method,f'{i}{j}',pa[ia],ca[ia],vb[ib]-va[ia],ss,unusable,cpg))
            print(chrom,method,'finished',flush=True)
            del ia,ib,pa,pb,ca,cb,va,vb,mats
    tmp=Path(os.environ['TMPDIR'])/f'pos_{chrom}.parquet'
    result=pd.concat(rows,ignore_index=True)
    result.to_parquet(tmp,index=False,compression='zstd')
    os.replace(tmp,WORK/f'{chrom}.parquet')

def call(chrom):
    subprocess.run([sys.executable,__file__,'--child',chrom],check=True)

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--child',choices=AUT)
    p.add_argument('--workers',type=int,default=2)
    p.add_argument('--resume',action='store_true')
    args=p.parse_args()
    WORK.mkdir(exist_ok=True)
    if args.child:
        run(args.child)
    else:
        todo=[chrom for chrom in AUT if not (args.resume and (WORK/f'{chrom}.parquet').exists())]
        with ThreadPoolExecutor(args.workers) as pool:
            list(pool.map(call,todo))
        tab=pd.concat([pd.read_parquet(WORK/f'{chrom}.parquet') for chrom in AUT],ignore_index=True)
        assert np.isfinite(tab.weighted_signal).all()
        tab.to_parquet(OUT/'position_profiles.parquet',index=False,compression='zstd')
        print(len(tab),'profile sums')
