# investigations/ring_dna/li_cg.py
"""Preserve all autosomal mouse CpG data from the published P0 and P39 allC files."""
import sys,time
from li_sources import *
from datetime import datetime,timezone

CACHE=W/'scratch/ring_dna/li'
OUTDIR=KEEP/'li'
EXE=KEEP/'li_cg'
SOURCE=TAB/'li_methylc_sources.tsv'
PROGRAM=HERE/'li_cg.cpp'


def log(*items):
    print(datetime.now(timezone.utc).isoformat(),*items,flush=True)


def download(r,path):
    size=int(r.size)
    if path.is_file() and path.stat().st_size==size:return
    assert r.url.startswith('https://ftp.ncbi.nlm.nih.gov/geo/samples/') and path.name==r.file
    # A terminated transfer is resumed using the server's byte-range support.
    cmd=['curl','-fsSL','--retry','3','--retry-connrefused','--connect-timeout','30',
         '--max-time','3600','--continue-at','-','--output',str(path),r.url]
    for attempt in range(5):
        log(r.gsm,'transfer',attempt+1,cmd)
        ret=subprocess.run(cmd,check=False)
        n=path.stat().st_size if path.exists() else 0
        log(r.gsm,'received',n,'of',size,'status',ret.returncode)
        if ret.returncode==0 and n==size:return
        if ret.returncode not in [7,18,22,28,52,56] or n>size:ret.check_returncode()
        assert n<=size
        time.sleep(3*(attempt+1))
    raise RuntimeError('unresolved transfer '+r.gsm)


def first_rows(path,records,n=4000):
    """Cross-check the C++ parser against a literal string walk before discarding the download."""
    hits=[]
    with gzip.open(path,'rt') as h:
        for line in h:
            ch,pos,strand,ctx,m,t,*_=line.rstrip().split('\t')
            if not (ctx.startswith('CG') and ch.isdigit() and 1<=int(ch)<=19):continue
            minus=int(strand=='-')
            hits.append((int(ch)+minus*32,int(pos)-1-minus,int(m),int(t)))
            if len(hits)>=n:break
    assert len(hits)==n
    np.testing.assert_array_equal(records[:n],hits)


def parse(r,src,encoded):
    info=encoded.with_suffix('.json')
    if info.is_file():
        z=json.loads(info.read_text())
        assert z['source']==hash_file(src) and z['executable']==hash_file(EXE)
        assert z['temporary']==hash_file(encoded)
        return z
    log(r.gsm,'parsing')
    x=subprocess.run([str(EXE),str(src),str(encoded)],check=True,capture_output=False,stdout=subprocess.PIPE,text=True)
    cols=['lines','strand_calls','m_tot','coverage_tot','minus']
    row=dict(zip(cols,map(int,x.stdout.strip().split('\t')),strict=True))
    assert row['strand_calls']*16==encoded.stat().st_size
    assert row['coverage_tot']>row['m_tot']>0
    log(r.gsm,'decoded',row)
    row.update(gsm=r.gsm,source=hash_file(src),temporary=hash_file(encoded),
               executable=hash_file(EXE),cpp=hash_file(PROGRAM),parser=hash_file(Path(__file__)))
    info.with_suffix('.pending').write_text(json.dumps(row,indent=2))
    info.with_suffix('.pending').replace(info)
    return row


def pack(r,src,encoded,meta,dst):
    records=np.memmap(encoded,dtype='<u4',mode='r',shape=(meta['strand_calls'],4))
    first_rows(src,records)
    codes=(records[:,0]%32).astype(int)
    n_by=np.bincount(codes,minlength=20)
    runs=np.r_[0,np.flatnonzero(codes[1:]!=codes[:-1])+1,len(codes)]
    assert (n_by[1:]>0).all()
    kept_m=kept_cov=0
    counts={}
    audit=[]
    for j,c in enumerate(AUTO,1):
        seq=np.load(C/(c+'.npz'))['pos']
        ix=np.flatnonzero(codes[runs[:-1]]==j)
        assert len(ix)==1,(c,runs)
        k=ix.item()
        block=records[runs[k]:runs[k+1]]
        assert n_by[j]==len(block)
        orient=block[:,0]>32
        dyad=block[:,1]
        loc=dyad.astype('i8')+orient
        assert np.all(np.diff(loc)>0),(r.gsm,c,np.sum(np.diff(loc)<=0))
        ii=np.searchsorted(seq,dyad)
        valid=(ii<len(seq))&(seq[np.minimum(ii,len(seq)-1)]==dyad)
        pct=float(valid.mean())
        # Methylpy used a strain-specific reference. Explicitly drop any sequence conflicts.
        assert pct>.995,(r.gsm,c,pct)
        imap=ii[valid]
        v=np.zeros((len(seq),2),np.uint64)
        np.add.at(v,imap,block[valid,2:])
        assert np.all(v[:,0]<=v[:,1]) and v.max()<=np.iinfo(np.uint32).max
        np.testing.assert_array_equal(v.sum(0),block[valid,2:].astype('u8').sum(0))
        ncovered=int((v[:,1]>0).sum())
        assert ncovered>=.75*len(seq)
        counts[c]=v.astype('<u4')
        audit.append(dict(gsm=r.gsm,chrom=c,observed_strands=len(ii),mismatched=int((~valid).sum()),
            max_coverage=int(v.max()),reference=len(seq),covered=ncovered,m=int(v[:,0].sum()),den=int(v[:,1].sum()),
            plus=int((~orient).sum()),minus=int(orient.sum()),first_0based=int(dyad[0]),last_0based=int(dyad[-1])))
        kept_m+=int(v[:,0].sum())
        kept_cov+=int(v[:,1].sum())
    assert sum(v['minus'] for v in audit)==meta['minus']
    assert kept_m<=meta['m_tot'] and kept_cov<=meta['coverage_tot']
    np.savez_compressed(dst,**counts)
    with np.load(dst) as f:
        for c in AUTO:np.testing.assert_array_equal(counts[c],f[c])
    return dict(**meta,coverage=kept_cov,modified=kept_m,rate=kept_m/kept_cov,sha256=hash_file(dst),
                file_bytes=dst.stat().st_size,chromosomes=audit,source_bytes=src.stat().st_size,
                sample=r.title,allc=r.url,chromosome_runs=len(runs)-1)


def one_sample(r):
    assert r.published and r.instrument=='Illumina NovaSeq 6000'
    info=OUTDIR/(r.gsm+'.json')
    dst=OUTDIR/(r.gsm+'.npz')
    src=CACHE/r.file
    encoded=CACHE/(r.gsm+'.bin')
    if info.is_file():
        row=json.loads(info.read_text())
        log(r.gsm,'checking completed file')
    else:
        log(r.gsm,'GiB free',round(shutil.disk_usage(W).free/1024**3,1))
        if shutil.disk_usage(W).free<60*1024**3:raise RuntimeError('inspect space before new transfer')
        download(r,src)
        meta=parse(r,src,encoded)
        row=pack(r,src,encoded,meta,dst)
        info.with_suffix('.tmp').write_text(json.dumps(row,indent=2))
        info.with_suffix('.tmp').replace(info)
    assert row['gsm']==r.gsm and hash_file(dst)==row['sha256'] and row['source_bytes']==r.size
    assert row['allc']==r.url and row['sample']==r.title and row['cpp']==hash_file(PROGRAM)
    assert row['parser']==hash_file(Path(__file__))
    assert src.parent==CACHE and encoded.parent==CACHE
    # Only our working transfer and scratch records. Retain SHA256 and the verified per-sample arrays.
    for p in (src,encoded,encoded.with_suffix('.json')):
        if p.exists():p.unlink()
    log(r.gsm,'saved and checked',row['rate'],row['coverage'],row['sha256'])
    return row


def main():
    CACHE.mkdir(parents=True,exist_ok=True)
    OUTDIR.mkdir(parents=True,exist_ok=True)
    data=read(SOURCE).query('published')
    assert data.gsm.tolist()==[f'GSM{i}' for i in LATE+DAY0]
    log('program',hash_file(EXE),'sources',hash_file(SOURCE))
    cases=[one_sample(r) for r in data.itertuples()]
    write(pd.DataFrame([t for case in cases for t in case.pop('chromosomes')]),TAB/'li_counts_chromosome.tsv')
    write(pd.DataFrame(cases),TAB/'li_counts.tsv')
    log('complete',len(cases))


if __name__=='__main__':main()
