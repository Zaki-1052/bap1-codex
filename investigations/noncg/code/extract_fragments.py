# investigations/noncg/code/extract_fragments.py
"""Build a compressed, reusable fragment index for GST checks, never index beside a source."""
from pathlib import Path
import sys,os,hashlib,subprocess,argparse,io
from concurrent.futures import ThreadPoolExecutor
import numpy as np
import h5py
import pandas as pd
import pysam
from measure import tracks,LENGTHS
from pilot_extract import OUT,AUT,sha256

INPUT=Path(os.environ.get('GST_BAM_DIR','/data2/rs_256/workdir/aligned.aug10/sorted'))
BASE=Path(os.environ['RAW'])/'fragments'
SCRATCH=Path(os.environ['TMPDIR'])
CPP=Path(os.environ['DEST'])/'code/read_fragments.cpp'
BIN=SCRATCH/'read_fragments'
MARINER=Path(os.environ['MARINER'])
DT=np.dtype([('start','<i4'),('span','<i4'),('chrom','<i2'),('quality','u1'),('dup','u1')])

def inputs():
    x=tracks().query("mark=='gst'").copy()
    files=[]
    for s in x.itertuples():
        name=Path(s.relative).name.removeprefix('sorted_').removesuffix('_norm_rnorm.bw')
        p=INPUT/name
        assert name.endswith('aligned_reads.bam') and p.is_file(),p
        assert f'_{s.condition}{s.replicate}_' in name and name.startswith(s.batch+'_')
        files.append(str(p))
    x['bam']=files
    assert x.bam.is_unique and len(x)==30
    return x

def check_bam(p,frags):
    sample=[]
    with pysam.AlignmentFile(str(p),'rb',require_index=False) as f:
        assert f.header['HD']['SO']=='coordinate'
        for chrom in AUT:assert f.get_reference_length(chrom)==LENGTHS[chrom]
        for a in f.fetch(until_eof=True):
            if (a.is_proper_pair and a.is_paired and not a.is_secondary and not a.is_supplementary and
                not a.is_unmapped and not a.mate_is_unmapped and a.reference_id==a.next_reference_id and
                a.template_length>0 and a.reference_name in AUT):
                sample.append((min(a.reference_start,a.next_reference_start),a.template_length,int(a.reference_name[3:]),a.mapping_quality,int(a.is_duplicate)))
                if len(sample)>=4096:break
    assert len(sample)==4096 and np.array_equal(np.array(sample,dtype=DT),frags[:4096])

def run(name):
    p=Path(inputs().set_index('track').at[name,'bam'])
    fn=SCRATCH/f'{name}.frag.bin'
    dest=BASE/(name+'.h5')
    proc=subprocess.run([str(BIN),str(p),str(fn)],text=True,stdout=subprocess.PIPE,check=True)
    report=pd.read_csv(io.StringIO(proc.stdout),sep='\t').iloc[0].to_dict()
    assert report['positive_tlen']==report['negative_tlen']
    assert report['n1']==report['n2'] and 2*report['n1']==report['proper_autosomal']
    size=fn.stat().st_size
    assert size==report['positive_tlen']*DT.itemsize
    z=np.memmap(fn,dtype=DT,mode='r')
    check_bam(p,z)
    report.update(path=str(p),size=p.stat().st_size,mtime_ns=p.stat().st_mtime_ns,track=name,
                  script_sha=sha256(Path(__file__)),cpp_sha=sha256(CPP))
    report['low_mapq']=int((z['quality']<30).sum())
    report['bam_dup_flag']=int(z['dup'].sum())
    report['gt500']=int((z['span']>500).sum())
    histogram=np.bincount(z['span'].clip(max=1000),minlength=1001)
    report['median_span']=int(histogram.cumsum().searchsorted((len(z)+1)//2))
    report['unique_fragments']=0
    ends=np.r_[0,np.flatnonzero(z['chrom'][:-1]!=z['chrom'][1:])+1,len(z)]
    assert len(ends)==20
    tmp=SCRATCH/f'{name}.incomplete.h5'
    with h5py.File(tmp,'w') as h:
        for a,b in zip(ends[:-1],ends[1:]):
            t=z[a:b]
            chrom='chr'+str(int(t['chrom'][0]))
            g=h.create_group(chrom)
            start,span,q=[t[k] for k in ('start','span','quality')]
            idx=np.lexsort((-q.astype(np.int16),span,start))
            start,span,q=[v[idx] for v in (start,span,q)]
            # Exact endpoint duplicates. Keep the highest MAPQ representative.
            unique=np.r_[True,(np.diff(start)!=0)|(np.diff(span)!=0)]
            report['unique_fragments']+=int(unique.sum())
            for key,arr in [('start',start),('length',span),('mapq',q),('unique',unique)]:
                g.create_dataset(key,data=arr,compression='gzip',compression_opts=1,shuffle=True)
        for k,v in report.items(): h.attrs[k]=v
        h['histogram']=histogram
        assert set(AUT).issubset(h.keys())
    del z
    os.replace(tmp,dest)
    fn.unlink() # Reproducible uncompressed scratch binary now stored in the compact HDF5 file.
    print(name,report['positive_tlen'],report['median_span'],report['inverted'],report['zero_tlen'],flush=True)

def launch(track):
    subprocess.run([sys.executable,__file__,'--child',track],check=True)

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--workers',type=int,default=3)
    p.add_argument('--child')
    p.add_argument('--resume',action='store_true')
    args=p.parse_args()
    BASE.mkdir(exist_ok=True)
    if args.child:run(args.child)
    else:
        compile_cmd=['g++','-O3','-Wall','-Wextra','-std=c++14','-o',str(BIN),str(CPP),'-I'+str(MARINER/'include'),'-L'+str(MARINER/'lib'),
                     '-Wl,-rpath,'+str(MARINER/'lib'),'-lhts']
        print(compile_cmd,sha256(CPP),flush=True)
        subprocess.run(compile_cmd,check=True)
        tab=inputs()
        ids=[k for k in tab.track if not (args.resume and (BASE/(k+'.h5')).is_file())]
        with ThreadPoolExecutor(args.workers) as pool:list(pool.map(launch,ids))
        rows=[];lengths=[]
        for name in tab.track:
            with h5py.File(BASE/(name+'.h5'),'r') as h:
                assert h.attrs['track']==name and h.attrs['script_sha']==sha256(Path(__file__))
                assert h.attrs['cpp_sha']==sha256(CPP)
                rows.append(dict(h.attrs))
                lengths.append(pd.DataFrame(dict(track=name,bp=np.arange(1001),fragments=h['histogram'][:])))
        pd.DataFrame(rows).to_csv(OUT/'GST_bam_qc.tsv',sep='\t',index=False)
        pd.concat(lengths).to_csv(OUT/'GST_length_distribution.tsv.gz',sep='\t',index=False)
        print('verified',len(rows),'libraries',flush=True)
