# investigations/noncg/code/panel_signals.py
"""Integrate the primary investigator's validated signal and CG panels with pilot regions."""
import os, sys, subprocess, argparse
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import numpy as np
import pandas as pd
import h5py,pysam
from pilot_extract import encode,CODE,REF,sha256
from pilot_regions import OUT,WORK,AUT,LABELS,CODES,n_overlaps
from pilot_quantify import load
from measure import load_cg,site_means,binned_average,ecolumns,get_signal,blacklists,tracks,LENGTHS,qc_samples

BASE=Path(os.environ['RAW'])/'panel'
CORE=Path(os.environ['RESEARCH'])/'code/core'
deps=['measure.py','common.py','track_catalog.py','bin_tracks.py','build_cg.py']
def motif_counts(chrom,start,end,seq):
    # Count reference cytosines in either orientation, based on the C position.
    # Counts at interval edges can use 1–2 adjacent nucleotides.
    cuts=np.unique(np.r_[0,start,end,LENGTHS[chrom]]).astype(np.int32)
    out=np.zeros((len(cuts),17),dtype=np.int64)
    ngc=np.zeros(len(cuts),dtype=np.int64)
    nn=np.zeros(len(cuts),dtype=np.int64)
    for a in range(0,len(cuts)-1,25000):
        b=min(len(cuts)-1,a+25000)
        part=cuts[a:b+1]
        lo,hi=int(part[0]),int(part[-1])
        for left in range(lo,hi,4_000_000):
            right=min(hi,left+4_000_000)
            i=np.searchsorted(part,left,side='right')-1
            j=np.searchsorted(part,right,side='left')
            local=part[i:j+1].copy()
            local[0],local[-1]=left,right
            s=seq[left+2:right+2]
            ch=(s==1)|(s==2)
            ngc[a+i+1:a+j+1]+=np.add.reduceat(ch,local[:-1]-left,dtype=np.int64)
            nn[a+i+1:a+j+1]+=np.add.reduceat(s==4,local[:-1]-left,dtype=np.int64)
            p=np.flatnonzero(ch).astype(np.int32)+left
            c=encode(seq,p)
            bounds=p.searchsorted(local)
            ix=np.repeat(np.arange(j-i,dtype=np.int32),np.diff(bounds))
            out[a+i+1:a+j+1]+=np.bincount(ix*17+c,minlength=17*(j-i)).reshape(-1,17)
    i,j=cuts.searchsorted(start),cuts.searchsorted(end)
    a=np.cumsum(out,axis=0)
    gc=np.cumsum(ngc)
    missing=np.cumsum(nn)
    df=pd.DataFrame((a[j]-a[i])[:,CODES],columns=['motif_'+c for c in LABELS])
    df['n_gc_base']=gc[j]-gc[i]
    df['n_N']=missing[j]-missing[i]
    return df

def collect(chrom):
    dst=BASE/f'{chrom}.parquet'
    tmp=Path(os.environ['TMPDIR'])/f'signal_{chrom}.parquet'
    t=pd.read_csv(WORK/f'{chrom}.tsv',sep='\t').rename(columns={'chr':'chrom'})
    with h5py.File(WORK/f'{chrom}.h5','r') as f:
        edges=f['tiles'][:]
        assert np.array_equal(f['row'][:],t.row)
    ti=pd.DataFrame(dict(row=-(np.arange(len(edges)-1)+1),chrom=chrom,start=edges[:-1],end=edges[1:]))
    ti['center0']=(ti.start+ti.end)//2
    q=pd.concat([t,ti],ignore_index=True)
    start=q.start.to_numpy(np.int32)
    end=q.end.to_numpy(np.int32)
    assert np.all((start>=0)&(end<=LENGTHS[chrom]))
    mid=q.center0.to_numpy(np.int32)
    with pysam.FastaFile(str(REF)) as fa:
        text='NN'+fa.fetch(chrom).upper()+'NN'
    seq=CODE[np.frombuffer(text.encode('ascii'),np.uint8)]
    m=motif_counts(chrom,start,end,seq)
    for i in np.random.default_rng(88).choice(len(q),size=100,replace=False):
        st=int(start[i]);en=int(end[i])
        ref=text[st+2:en+2]
        # Independent direct scan. Include both possible reference orientations.
        check=sum((text[j:j+3]=='CAC') or (text[j-2:j+1]=='GTG') for j in range(st+2,en+2))
        assert check==m.motif_CAC.iat[i]
        assert ref.count('G')+ref.count('C')==m.n_gc_base.iat[i]
    del seq,text
    pos,rates=load_cg(chrom)
    with np.load(Path(os.environ['WORK'])/'retained/cg'/f'{chrom}.npz') as f:
        assert (f['sample_id']==qc_samples().sample_id.to_numpy()).all()
    common=np.isfinite(rates).all(axis=(1,2))
    q['nref']=pos.searchsorted(end)-pos.searchsorted(start)
    q['ncg'],vals=site_means(pos[common],rates[common],start,end)
    for r in [200,300,500,1000,2500,5000]:
        q[f'nref_{r}']=pos.searchsorted(mid+r+1)-pos.searchsorted(mid-r-1)
    for name,df in blacklists().items():
        ref=df.loc[df.chrom==chrom]
        q['core_'+name]=n_overlaps(q,ref)>0
    attrs=tracks()
    data={name:mat for name,mat in zip(ecolumns(),vals.reshape(len(q),-1).T)}
    del pos,rates,vals
    for s in attrs.itertuples():
        v=get_signal(chrom,s.track)
        data[s.track]=binned_average(v,start,end).astype(np.float32)
        if s.stage=='adult' and s.mark in ['ac','me3','ub','gst','atac','k36me2','k36me3']:
            data[s.track+'_w5']=binned_average(v,np.maximum(0,mid-2500),np.minimum(mid+2501,LENGTHS[chrom])).astype(np.float32)
    meta=pd.concat([q,m,pd.DataFrame(data)],axis=1)
    meta.to_parquet(tmp,compression='zstd',index=False)
    os.replace(tmp,dst)
    print(chrom,meta.shape,int(meta.ncg.sum()),flush=True)

def call(chrom):
    subprocess.run([sys.executable,__file__,'--child',chrom],check=True)

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--workers',type=int,default=2)
    p.add_argument('--child',choices=AUT)
    args=p.parse_args()
    BASE.mkdir(exist_ok=True)
    if args.child:
        collect(args.child)
    else:
        deps=[CORE/k for k in deps]+[Path(os.environ['RESEARCH'])/'manifests/chromatin_tracks.tsv',Path(os.environ['RESEARCH'])/'results/core/individual_tracks.tsv',REF,Path(str(REF)+'.fai')]
        pd.DataFrame([dict(source=str(path),sha256=sha256(path)) for path in deps]).to_csv(OUT/'panel_inputs.tsv',sep='\t',index=False)
        with ThreadPoolExecutor(max_workers=args.workers) as pool:
            list(pool.map(call,AUT))
        a=load()
        b=pd.concat([pd.read_parquet(BASE/f'{chrom}.parquet',columns=['row','chrom','start','end','nref','ncg']) for chrom in AUT],ignore_index=True)
        print('Tiles',len(b[b.row<0]))
        b=b.loc[b.row>=0].sort_values('row').reset_index(drop=True)
        assert np.array_equal(a['row'],b['row']) and np.array_equal(a.chr,b.chrom)
        assert np.array_equal(a.start,b.start) and np.array_equal(a.end,b.end)
        assert (b.nref>=b.ncg).all()
        print('Validated inputs',b.shape)
