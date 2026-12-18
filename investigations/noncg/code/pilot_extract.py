# investigations/noncg/code/pilot_extract.py
"""Recover sequence context at all observed mouse autosomal sites in pilot tracks."""
import os
import re
import hashlib
from concurrent.futures import ThreadPoolExecutor
import subprocess,sys
os.environ['POLARS_MAX_THREADS']='1'
import polars as pl
from pathlib import Path
import numpy as np
import pandas as pd
import pysam, pyBigWig, h5py

ROOT=Path(os.environ['REPOS'])
OUT=Path(os.environ['DEST'])/'results'
CACHE=Path(os.environ['RAW'])/'pilot'
REF=Path(os.environ['REFFA'])
SITES=ROOT/'sdsc/noncg_bigwigs/bigwigs'
LOGS=ROOT/'mariner_hi-c/biomodal/non_cg_analysis/bigwigs/logs'
SAMPLES=['ctrl_3139','ctrl_3200','mut_3201','mut_3391']
TRACKS={f'{method}_{sid}': SITES/method/f'{sid}.nonCG.bw' for method in ['emseq','wgbs'] for sid in SAMPLES}
AUT=[f'chr{i}' for i in range(1,20)]
CODE=np.full(256,4,np.uint8)
CODE[[ord(x) for x in 'ACGT']]=np.arange(4,dtype=np.uint8)
CTX=['C'+x+y for x in 'ACGT' for y in 'ACGT']+['other']
BLOCK=6_000_000

def sha256(f):
    with open(f,'rb') as h:
        return hashlib.file_digest(h,'sha256').hexdigest()

def encode(seq,p):
    """Two following bases in the orientation with a C. seq is padded by 2 on both sides."""
    center=seq[p+2]
    fwd=center==1
    n1=np.where(fwd,seq[p+3],3-seq[p+1])
    n2=np.where(fwd,seq[p+4],3-seq[p])
    # Complement of N (4) in uint8 is 255. Reserve sentinel 16 for incomplete or invalid calls.
    return np.where((fwd|(center==2))&(n1<4)&(n1!=2)&(n2<4),4*n1+n2,16).astype(np.uint8)

def direct(seq,p):
    word=seq[p+2:p+5] if seq[p+2]=='C' else seq[p:p+3].translate(str.maketrans('ACGT','TGCA'))[::-1]
    return CTX.index(word) if re.fullmatch('C[ACT][ACGT]',word) else 16

def test():
    rng=np.random.default_rng(148)
    seq='NN'+''.join(rng.choice(list('ACGTN'),size=15000))+'NN'
    x=encode(CODE[np.frombuffer(seq.encode(),np.uint8)],np.arange(15000))
    y=np.array([direct(seq,i) for i in range(15000)])
    np.testing.assert_array_equal(x,y)
    assert set(y)=={i for i in range(17) if i not in [8,9,10,11]}

def expected_wgbs(track):
    method,sid=track.split('_',1)
    log,=list(LOGS.glob(f'{method}_noncg_to_bedgraph_*_{SAMPLES.index(sid)}.out'))
    counts=dict(re.findall(r'(chr[0-9XYM]+)\.\.\. (?:[^\n]+\n)?(\d+) sites',log.read_text()))
    assert len(counts)==22
    return {k:int(v) for k,v in counts.items()}

def ucsc_intervals(path,chrom,size):
    # The WGBS files have overlapping chromosome ranges in the R-tree index.
    # pyBigWig misses whole chromosomes. Use UCSC for the affected part and check
    # every chromosome against original export logs.
    bed=Path(os.environ['TMPDIR'])/(chrom+'.bedGraph')
    cmd=[str(Path(os.environ['MARINER'])/'bin/bigWigToBedGraph'),
         '-udcDir='+os.environ['XDG_CACHE_HOME'],'-chrom='+chrom,str(path),str(bed)]
    subprocess.run(cmd,check=True)
    tab=pl.read_csv(bed,separator='\t',has_header=False,new_columns=['chr','a','b','v'],
                    schema_overrides={'a':pl.Int32,'b':pl.Int32,'v':pl.Float32})
    assert tab['chr'].unique().to_list()==[chrom]
    a,b,v=(tab[k].to_numpy() for k in ['a','b','v'])
    assert a.min()>=0 and b.max()<=size and (b>a).all() and (a[1:]>=b[:-1]).all() and np.isfinite(v).all()
    bed.unlink()  # intermediate only, all sites and fractions are about to be retained
    return a,b,v

def write_group(g,seq,chrom,size,bw,chrom_text,track):
    stats=dict(n_obs=0,n_invalid=0,positive=0,sum_fraction=0.,validated=0)
    arrays={k:g.create_dataset(k,(0,),maxshape=(None,),chunks=(262144,),compression='gzip',compression_opts=1,shuffle=True,dtype=t)
            for k,t in [('p','<i4'),('c','u1'),('v','<f4')]}
    use_ucsc=track.startswith('wgbs') and int(chrom[3:])>=10
    if use_ucsc: starts,ends,values=ucsc_intervals(TRACKS[track],chrom,size)
    for a in range(0,size,BLOCK):
        b=min(a+BLOCK,size)
        if use_ucsc:
            lo=ends.searchsorted(a,side='right')
            hi=starts.searchsorted(b)
            if hi==lo: continue
            widths=ends[lo:hi]-starts[lo:hi]
            widths[0]-=max(0,a-starts[lo])
            widths[-1]-=max(0,ends[hi-1]-b)
            offsets=np.maximum(a,starts[lo:hi])-a
            ix=np.arange(widths.sum(),dtype=np.int32)
            ix+=np.repeat(offsets-widths.cumsum(dtype=np.int32)+widths,widths)
            v=np.full(b-a,np.nan,dtype=np.float32)
            v[ix]=np.repeat(values[lo:hi],widths)
        else:
            v=bw.values(chrom,a,b,numpy=True)
        assert len(v)==b-a
        p=np.flatnonzero(np.isfinite(v)).astype(np.int32)
        if not len(p): continue
        val=v[p]
        if val.min()<0 or val.max()>1: raise ValueError('Expected fraction, got unscaled value')
        p+=a
        code=encode(seq,p)
        # Uniformly spaced records. Verify both reference orientation and the original single-base measurements independently.
        idx=np.arange(0,len(p),max(1,len(p)//3))[:3]
        for i in idx:
            pp=int(p[i])
            assert direct(chrom_text,pp)==code[i]
            if use_ucsc:
                ix=starts.searchsorted(pp,side='right')-1
                assert starts[ix]<=pp<ends[ix] and values[ix]==val[i]
            else:
                f=bw.intervals(chrom,pp,pp+1)
                assert len(f)==1 and f[0]==(pp,pp+1,float(val[i]))
        stats['validated']+=len(idx)
        n=stats['n_obs']
        m=n+len(p)
        for k,x in [('p',p),('v',val),('c',code)]:
            arrays[k].resize((m,))
            arrays[k][n:m]=x
        stats['n_obs']=m
        stats['n_invalid']+=int((code==16).sum())
        stats['positive']+=int((val>0).sum())
        stats['sum_fraction']+=float(val.sum(dtype=np.float64))
    if stats['n_obs']==0 or stats['n_invalid']/stats['n_obs']>0.001:
        raise ValueError(f'Unexpected non-CH or unmapped sequence contexts {chrom} {stats}')
    if track.startswith('wgbs'):
        assert stats['n_obs']==expected_wgbs(track)[chrom]
    for k,v in stats.items(): g.attrs[k]=v
    return stats

def extract(chrom):
    filename=CACHE/f'{chrom}.h5'
    tmp=Path(os.environ['TMPDIR'])/f'{chrom}.incomplete.h5'
    script_sha=sha256(Path(__file__))
    if filename.exists():
        with h5py.File(filename,'r') as x:
            # Earlier successful chromosome files are exact for CHR1-9, as tested against source logs.
            archived=Path(os.environ['DEST'])/'records/pilot_extract_lexical_error.py'
            if x.attrs['source_sha']!=script_sha:
                assert int(chrom[3:])<10 and x.attrs['source_sha']==sha256(archived)
            for t in TRACKS:
                if t.startswith('wgbs'):
                    assert x[t].attrs['n_obs']==expected_wgbs(t)[chrom]
            assert set(x.keys())==set(TRACKS)
            for k,v in TRACKS.items():
                assert x[k].attrs['source_size']==v.stat().st_size and x[k].attrs['source_mtime']==v.stat().st_mtime_ns
            return [dict(chr=chrom,track=track,**dict(x[track].attrs)) for track in TRACKS]
    rows=[]
    with pysam.FastaFile(str(REF)) as fa:
        text='NN'+fa.fetch(chrom).upper()+'NN'
        size=fa.get_reference_length(chrom)
    assert len(text)==size+4
    seq=CODE[np.frombuffer(text.encode('ascii'),np.uint8)]
    with h5py.File(tmp,'w') as out:
        out.attrs['source_sha']=script_sha
        out.attrs['chromosome']=chrom
        out.attrs['contexts']=CTX
        for track,path in TRACKS.items():
            with pyBigWig.open(str(path)) as bw:
                if bw.chroms(chrom)!=size: raise ValueError('mm10 chromosome length does not agree')
                g=out.create_group(track)
                g.attrs.update(source_size=path.stat().st_size,source_mtime=path.stat().st_mtime_ns)
                stats=write_group(g,seq,chrom,size,bw,text,track)
                rows.append(dict(chr=chrom,track=track,**dict(g.attrs)))
                print(chrom,track,stats,flush=True)
    os.replace(tmp,filename)
    return rows

def inputs():
    records=[]
    for name,path in TRACKS.items():
        method,sample=name.split('_',1)
        log,=list(LOGS.glob(f'{method}_noncg_to_bedgraph_*_{SAMPLES.index(sample)}.out'))
        s=log.read_text()
        assert 'Complete: '+sample in s
        n=int(re.search('Sites: ([0-9,]+)',s).group(1).replace(',',''))
        with pyBigWig.open(str(path)) as b:
            assert n==b.header()['nBasesCovered']
            assert 0<=b.header()['minVal'] and b.header()['maxVal']<=1
        records.append(dict(track=name,path=str(path),agrees_log=str(log),n_sites_all_chroms=n,size=path.stat().st_size,
                            mtime_ns=path.stat().st_mtime_ns))
    pd.DataFrame(records).to_csv(OUT/'pilot_inputs.tsv',index=False,sep='\t')

def launch(chrom):
    # Use independent processes without POSIX semaphores. The EC2 sandbox has read-only /dev/shm.
    subprocess.run([sys.executable,__file__,'--child',chrom],check=True)
    return extract(chrom)

if __name__=='__main__':
    import argparse
    p=argparse.ArgumentParser()
    p.add_argument('--workers',type=int,default=3)
    p.add_argument('--test-only',action='store_true')
    p.add_argument('--child',choices=AUT)
    args=p.parse_args()
    if args.child:
        extract(args.child)
        raise SystemExit
    test()
    inputs()
    print('Sequence and header tests passed.',flush=True)
    print(pysam.__version__,pyBigWig.__version__,h5py.__version__,np.__version__)
    if args.test_only: raise SystemExit
    assert REF.is_file() and Path(str(REF)+'.fai').is_file()
    with ThreadPoolExecutor(max_workers=args.workers) as workers:
        rows=[row for block in workers.map(launch,AUT) for row in block]
    d=pd.DataFrame(rows)
    for name,path in TRACKS.items():
        n=d.loc[d.track==name,'n_obs'].sum()
        if name.startswith('wgbs'):
            n+=sum(expected_wgbs(name)[c] for c in ['chrX','chrY','chrM'])
        else:
            with pyBigWig.open(str(path)) as b:
                for c in ['chrX','chrY','chrM']:
                    for a in range(0,b.chroms(c),BLOCK):
                        n+=np.isfinite(b.values(c,a,min(a+BLOCK,b.chroms(c)),numpy=True)).sum()
        with pyBigWig.open(str(path)) as b:
            assert n==b.header()['nBasesCovered'],(name,n,b.header())
    d.to_csv(OUT/'pilot_extract_qc.tsv' ,sep='\t',index=False)
    print(d.groupby('track')[['n_obs','n_invalid','positive','sum_fraction','validated']].sum())
