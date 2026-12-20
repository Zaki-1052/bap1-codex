# investigations/discordance/code/extract_ch.py
"""Match adult EM-seq group tracks by cytosine, preserving the unrounded fractions."""
import sys, subprocess, time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import numpy as np
import pandas as pd
import pyBigWig, pysam, h5py
from common import R, W, P, FA, AUTO, LENGTHS, hash_file, read, write

HERE=Path(__file__).resolve().parents[1]
OUT=W/'retained/discordance'
SCR=W/'scratch/discordance'
BW=[P/'new/noncg-combined'/f'nonCG_{g}.bw' for g in ('ctrl','mut')]
KEYS=['CAC','CC','CTC','other_CA']
STEP=5_000_000

def extract(chrom):
    t=time.monotonic()
    n=LENGTHS[chrom]
    baseline=pd.read_parquet(W/f'retained/contacts/deep/{chrom}.parquet',use_threads=False)
    original=read(R/'investigations/noncg/results/combined_qc.tsv').set_index('chr').loc[chrom]
    assert np.array_equal(baseline.start,np.arange(0,n,25000))
    dest=OUT/f'{chrom}.h5'
    tmp=SCR/f'{chrom}.h5'
    total=np.zeros(3,np.int64)
    with pysam.FastaFile(str(FA)) as f, h5py.File(tmp,'w') as out:
        tracks=[pyBigWig.open(str(path)) for path in BW]
        assert all(b.chroms(chrom)==n for b in tracks)
        out.attrs['chrom']=chrom
        for k in KEYS:
            g=out.create_group(k)
            for field,dtype in [('p','i4'),('ctrl','f4'),('mut','f4')]:
                g.create_dataset(field,(0,),maxshape=(None,),chunks=(262144,),dtype=dtype,compression='gzip',compression_opts=1,shuffle=True)
        for start in range(0,n,STEP):
            end=min(start+STEP,n)
            ref=('NN' if start==0 else '')+f.fetch(chrom,max(0,start-2),min(end+2,n)).upper()+'N'*max(0,end+2-n)
            b=np.frombuffer(ref.encode(),dtype='S1')
            x,y=[bw.values(chrom,start,end,numpy=True) for bw in tracks]
            assert len(ref)==len(x)+4==len(y)+4
            common=np.isfinite(x)&np.isfinite(y)
            total+=[np.isfinite(x).sum(),np.isfinite(y).sum(),common.sum()]
            c=b[2:-2]
            fwd=common&(c==b'C')&(b[4:]!=b'N')
            rev=common&(c==b'G')&(b[:-4]!=b'N')
            for k in KEYS:
                # The reverse strand has its C at a reference G. CAC appears as GTG.
                if k=='CAC':
                    use=(fwd&(b[3:-1]==b'A')&(b[4:]==b'C'))|(rev&(b[1:-3]==b'T')&(b[:-4]==b'G'))
                elif k=='CC':
                    use=(fwd&(b[3:-1]==b'C'))|(rev&(b[1:-3]==b'G'))
                elif k=='CTC':
                    use=(fwd&(b[3:-1]==b'T')&(b[4:]==b'C'))|(rev&(b[1:-3]==b'A')&(b[:-4]==b'G'))
                else:
                    assert k=='other_CA'
                    use=(fwd&(b[3:-1]==b'A')&(b[4:]!=b'C'))|(rev&(b[1:-3]==b'T')&(b[:-4]!=b'G'))
                ix=np.flatnonzero(use)
                if not len(ix):continue
                for fld,data in zip(['p','ctrl','mut'],[ix+start,x[ix],y[ix]],strict=True):
                    arr=out[k][fld]
                    m=len(arr)
                    arr.resize((m+len(ix),))
                    arr[m:]=data
        for b in tracks:b.close()
        np.testing.assert_array_equal(total,original[['n_ctrl','n_mut','n_common']].to_numpy())
        # Reconcile every bin, including both genotypes separately, with Phase 1.
        for k in KEYS:
            p=out[k]['p'][:]
            assert np.all(np.diff(p)>0)
            group=p//25000
            for fld in ['n','ctrl','mut']:
                val=out[k][fld][:] if fld!='n' else None
                if val is not None: assert val.min()>=0 and val.max()<=1
                obs=np.bincount(group,weights=val,minlength=len(baseline))
                np.testing.assert_allclose(obs,baseline[f'all_{k}_{fld}'],rtol=1.e-10,atol=1.e-10)
            out[k].attrs['n']=len(p)
    tmp.replace(dest)
    print(chrom,'verified',total,'seconds',round(time.monotonic()-t,1),flush=True)

def launch(c):
    subprocess.run([sys.executable,'-u',__file__,c],check=True)

def main():
    ref=read(R/'investigations/contacts/results/deep_files.tsv')
    rows=[]
    for p in [FA,*BW]:
        hit=ref[ref.path.map(lambda v:Path(v).name)==p.name]
        assert len(hit)==1 and p.stat().st_size==hit.bytes.item()
        assert hash_file(p)==hit.sha256.item()
        print(p,hit.sha256.item())
    with ThreadPoolExecutor(5) as executor:
        list(executor.map(launch,AUTO))
    for c in AUTO:
        path=OUT/f'{c}.h5'
        with h5py.File(path) as h:
            rows.append(dict(chrom=c,bytes=path.stat().st_size,sha256=hash_file(path),**{k:h[k].attrs['n'] for k in KEYS}))
    write(pd.DataFrame(rows),HERE/'results/em_counts.tsv')
    print(pd.DataFrame(rows).sum(numeric_only=True))

if __name__=='__main__':
    if len(sys.argv)>1:extract(sys.argv[1])
    else:main()
