# investigations/noncg/code/dna_matched.py
"""Choose CAC-vs-CTC matched 200 bp segments by sequence alone, one pair per 10 kb tile."""
import argparse,sys,subprocess,os
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import pandas as pd
import numpy as np
import pysam
from pilot_extract import AUT,OUT,REF,ROOT,sha256
from panel_features import RESULT
from measure import get_signal,tracks,load_cg
from intratile import SELECTORS,track_table

DNA=Path(os.environ['RAW'])/'matched_dna'
SRC=Path(os.environ['RAW'])/'intratile/chosen.parquet'
EXCL=['main','exactGC','noCG','noCG_pad100','noCG_pad200','noSimple','noRepeat','noGST_peak','zero_GCgap_noCG']
def mask_repeats():
    f=ROOT/'emseq-repo/rmsk.txt.gz'
    print(f,sha256(f),flush=True)
    r=pd.read_csv(f,sep='\t',header=None,usecols=[5,6,7,11],dtype={5:'category',6:'i4',7:'i4',11:'category'})
    r=r[r[5].isin(AUT)]
    print('repeat classes',r[11].value_counts().to_dict())
    hits=pd.read_csv(OUT/'pilot_regions.tsv.gz',sep='\t',low_memory=False,usecols=['chr','start','end','feature'])
    for chrom in AUT:
        a=r[r[5]==chrom]
        assert (a[6]<a[7]).all()
        b=hits[(hits.chr==chrom)&hits.feature.isin(['GST401','GSTbroad'])]
        np.savez(DNA/f'{chrom}_masks.npz',repeats=a[[6,7]].to_numpy(),simple=a.loc[a[11].isin(['Simple_repeat','Low_complexity']),[6,7]].to_numpy(),
                 peaks=b[['start','end']].to_numpy())

def intervals_overlap(v,a,b):
    return np.searchsorted(np.sort(v[:,0]),b,'left')>np.searchsorted(np.sort(v[:,1]),a,'right')

def dna(chrom,d):
    with pysam.FastaFile(str(REF)) as fa:text=fa.fetch(chrom).upper()
    ref=np.frombuffer(text.encode(),dtype='u1')
    starts=d.start.to_numpy('i4')[:,None]+np.arange(0,10000,200,dtype='i4')
    c,g,a,t=[ord(x) for x in 'CGAT']
    # Count full words contained in the interval, not C positions using adjacent bases.
    counts={k:np.zeros_like(starts,dtype='i2') for k in ['CAC','CTC','CG','GC']}
    for lo in range(0,len(starts),100):
        x=ref[starts[lo:lo+100,:,None]+np.arange(200,dtype='i4')]
        counts['GC'][lo:lo+100]=((x==g)|(x==c)).sum(2)
        counts['CG'][lo:lo+100]=((x[:,:,:-1]==c)&(x[:,:,1:]==g)).sum(2)
        cc=(x[:,:,:-2]==c)&(x[:,:,2:]==c)
        gg=(x[:,:,:-2]==g)&(x[:,:,2:]==g)
        y=x[:,:,1:-1]
        counts['CAC'][lo:lo+100]=((cc&(y==a))|(gg&(y==t))).sum(2)
        counts['CTC'][lo:lo+100]=((cc&(y==t))|(gg&(y==a))).sum(2)
    # Independent check by overlapping regular expressions from a sequence string.
    import re
    for i,j in zip(*np.random.default_rng(361+int(chrom[3:])).integers([len(d),50],size=(48,2)).T):
        st=int(starts[i,j])
        u=text[st:st+200]
        assert len(re.findall('(?=CAC|GTG)',u))==counts['CAC'][i,j]
        assert len(re.findall('(?=CTC|GAG)',u))==counts['CTC'][i,j]
        assert u.count('CG')==counts['CG'][i,j]
    pos=np.flatnonzero((ref[:-1]==c)&(ref[1:]==g)).astype('i4')
    flags={}
    for k,rad in [('noCG',0),('noCG_pad100',100),('noCG_pad200',200)]:
        flags[k]=pos.searchsorted(starts-rad-1)==pos.searchsorted(starts+200+rad)
    with np.load(DNA/f'{chrom}_masks.npz') as data:
        for k,tag in [('noSimple','simple'),('noRepeat','repeats'),('noGST_peak','peaks')]:
            flags[k]=~intervals_overlap(data[tag],starts,starts+200)
    return starts,counts,flags

def choose(chrom,d):
    starts,x,flags=dna(chrom,d)
    u,v=np.triu_indices(50,2)
    i=np.arange(len(d))
    g=x['CAC']+x['CTC']
    same=(x['CG'][:,u]==x['CG'][:,v])&(g[:,u]==g[:,v])
    gc=np.abs(x['GC'][:,u]-x['GC'][:,v])
    score_diff=x['CAC'][:,u]-x['CAC'][:,v]
    keep=same&(gc<=4)&(np.abs(score_diff)>=3)
    # Minimize GC-count gap first, then distance, then maximize CAC difference.
    # Leftmost wins any exact ties. No chromatin or methylation data enter this choice.
    cost=gc.astype('i4')*10000+(v-u)[None,:].astype('i4')*100-np.abs(score_diff)
    all_rows=[]
    for subset in EXCL:
        use=keep.copy()
        if subset in ('exactGC','zero_GCgap_noCG'):use&=(gc==0)
        if subset not in ['main','exactGC']:
            ok=flags['noCG'] if subset=='zero_GCgap_noCG' else flags[subset]
            use&=ok[:,u]&ok[:,v]
        k=use.any(1)
        chosen=np.argmin(np.where(use,cost,np.iinfo(np.int32).max),axis=1)
        h=score_diff[i,chosen]>0
        high=np.where(h,u[chosen],v[chosen])
        low=np.where(h,v[chosen],u[chosen])
        rows=d.loc[k,['chr','row','start']+SELECTORS].rename(columns={'start':'tile_start'}).copy()
        rows['subset']=subset
        rows['n_candidate_pairs']=use.sum(1)[k]
        for pos,side in [(high,'CAC'),(low,'CTC')]:
            rows[side+'_start']=starts[i,pos][k]
            for key in x:rows[side+'_'+key]=x[key][i,pos][k]
        assert (rows.CAC_CAC-rows.CTC_CAC>=3).all()
        assert (rows.CAC_CAC+rows.CAC_CTC==rows.CTC_CAC+rows.CTC_CTC).all()
        assert (rows.CAC_CG==rows.CTC_CG).all()
        assert (np.abs(rows.CAC_GC-rows.CTC_GC)<=4).all()
        all_rows.append(rows)
    pairs=pd.concat(all_rows,ignore_index=True)
    print(chrom,pairs.groupby('subset').size().to_dict(),flush=True)
    return pairs

def run(chrom):
    d=pd.read_parquet(SRC,filters=[('chr','=',chrom)])
    pairs=choose(chrom,d)
    coords,idx=np.unique(pairs[['CAC_start','CTC_start']].to_numpy().ravel(),return_inverse=True)
    idx=idx.reshape(-1,2)
    # Each segment has exactly four untouched 50 bp bins.
    assert (coords%50==0).all()
    ix=coords[:,None]//50+np.arange(4)
    meta=track_table()
    cols={track:get_signal(chrom,track)[ix].mean(1) for track in meta.track}
    cg,r=load_cg(chrom)
    use=np.isfinite(r[:,8:,:]).all(axis=(1,2))
    for k,tag in enumerate(['mc','hmc']):
        for label,ss in [('ctrl',slice(8,12)),('mut',slice(12,16))]:
            frac=r[use,ss,k].mean(1)
            cum=np.r_[0.,frac.cumsum(dtype='f8')]
            cols[tag+'_'+label]=cum[cg[use].searchsorted(coords+200)]-cum[cg[use].searchsorted(coords)]
    cols['n_sites']=cg[use].searchsorted(coords+200)-cg[use].searchsorted(coords)
    for j,tag in enumerate(['CAC','CTC']):
        pairs[tag+'_id']=idx[:,j]
    dat=pd.DataFrame(cols)
    dat.insert(0,'start',coords)
    pairs.to_parquet(DNA/f'{chrom}_pairs.parquet',index=False,compression='zstd')
    dat.to_parquet(DNA/f'{chrom}_observations.parquet',index=False,compression='zstd')
    print('Done',chrom,len(dat),flush=True)

def launch(chrom):
    subprocess.run([sys.executable,__file__,'--child',chrom],check=True)

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--child',choices=AUT)
    p.add_argument('--workers',type=int,default=2)
    args=p.parse_args()
    DNA.mkdir(exist_ok=True)
    if args.child:
        run(args.child)
    else:
        mask_repeats()
        with ThreadPoolExecutor(args.workers) as pool:list(pool.map(launch,AUT))
        d=pd.concat([pd.read_parquet(DNA/f'{chrom}_pairs.parquet') for chrom in AUT],ignore_index=True)
        d.to_parquet(OUT/'motif_matched_pairs.parquet',index=False,compression='zstd')
        print('pair counts',d.groupby('subset').size())
