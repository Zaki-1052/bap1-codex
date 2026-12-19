# investigations/polycomb/code/parmar_align.py
"""Process one 3-million-spot portion of the normal H3K27me1 reference.

Use SRA Normalized archives because the original S3 sources are listed for
cloud delivery only. Keep 101 bp PE spot order and verify every identifier.
Run from a fresh interpreter per stage to bound scratch and lost work.
"""
from parmar_metadata import *
from checkpoint_me3 import BIN,INDEX,PACK,SOURCE,DT,METRICS,pa,pq
from barcode import survey
import gzip

def ranges(r):
    """Inclusive, one-based SRA ranges, spanning precisely one complete run."""
    return [(i+1,start,min(start+CHUNK_SIZE-1,r.reads)) for i,start in
            enumerate(range(1,r.reads+1,CHUNK_SIZE))]

def spot_reads(r,folder,path,start,end):
    """Stream one public interval, requiring both mates of every expected spot."""
    fq=[folder/f'raw{i}.fastq' for i in (1,2)]
    cmd=vdb('vdb-dump',[path,'--disable-multithreading','--rows',f'{start}-{end}','--format','fastq1'])
    p=subprocess.Popen(cmd,stdout=subprocess.PIPE,env=config(folder),cwd=folder,bufsize=2**20)
    count=0
    try:
        rows=p.stdout
        with fq[0].open('wb') as a,fq[1].open('wb') as b:
            for i in range(start,end+1):
                prefix=f'@{path.name}.{i}'.encode()
                for suffix,handle in [(b'1',a),(b'2',b)]:
                    h=rows.readline()
                    seq=rows.readline()
                    sep=rows.readline()
                    qual=rows.readline()
                    if h.split(b' ',1)[0]!=prefix+b'.'+suffix:
                        raise ValueError(('unexpected SRA record',r.accession,i,suffix,h.split(b' ',1)[0]))
                    assert len(seq)==len(qual)==102 and sep.startswith(b'+') and seq.endswith(b'\n') and qual.endswith(b'\n')
                    handle.write(prefix+b'/'+suffix+b'\n'+seq+b'+\n'+qual)
                count+=1
            if rows.readline():raise ValueError('more records than requested')
    finally:
        p.stdout.close()
        status=p.wait()
        log('vdb-dump returned',status,'verified spots',count)
    assert status==0 and count==end-start+1
    if start==1:survey(r.accession,fq,100000)
    return fq

def trim(r,folder,path,start,end):
    proof=folder/'trim.json'
    names=[folder/f'trim{i}.fastq.gz' for i in [1,2]]
    if proof.exists():
        meta=json.loads(proof.read_text())
        assert meta['bounds']==[start,end] and all(hash_file(f)==meta['hashes'][f.name] for f in names)
        return names,meta
    inputs=spot_reads(r,folder,path,start,end)
    cmd=[BIN/'fastp','-i',inputs[0],'-I',inputs[1],'-o',names[0],'-O',names[1],
         '--thread','1','--length_required','20','--detect_adapter_for_pe','--trim_poly_g','--compression','1',
         '--json',folder/'fastp.json','--html',folder/'fastp.html']
    subprocess.run(cmdline(cmd),check=True,cwd=folder,env=config(folder))
    details=json.loads((folder/'fastp.json').read_text())
    raw=details['summary']['before_filtering']
    after=details['summary']['after_filtering']
    assert raw['total_reads']==2*(end-start+1) and raw['total_bases']==202*(end-start+1)
    assert 0<after['total_reads']<=raw['total_reads'] and after['total_reads']%2==0
    meta=dict(bounds=[start,end],hashes={f.name:hash_file(f) for f in names},
              pre=raw,post=after,filtering=details['filtering_result'],duplication=details['duplication'])
    save(proof,meta)
    for f in [*inputs,folder/'fastp.json',folder/'fastp.html']:f.unlink()
    return names,meta

def batch(inputs,folder,out,offset,number,threads):
    """Map exactly [offset,offset+number) trimmed pairs. Keep all zero-hit records in the count."""
    cmd=[BIN/'bowtie2','-p',str(threads),'--dovetail','--phred33','--seed','1',
         '-s',str(offset),'-u',str(number),'-x',INDEX,'-1',inputs[0],'-2',inputs[1]]
    p=subprocess.Popen(cmdline(cmd),stdout=subprocess.PIPE,cwd=folder)
    try:
        q=subprocess.run(cmdline([PACK,'-',out]),stdin=p.stdout,stdout=subprocess.PIPE,cwd=folder)
    finally:
        p.stdout.close()
        status=p.wait()
    log('offset',offset,'number',number,'bowtie2 exit',status,'reader exit',q.returncode)
    if status or q.returncode:raise RuntimeError((folder,offset,status,q.returncode))
    metrics=dict(zip(METRICS,map(int,q.stdout.split()),strict=True))
    assert out.stat().st_size==metrics['autosomes']*DT.itemsize and metrics['all_pairs']==number
    return dict(offset=offset,number=number,sha=hash_file(out),threads=threads,**metrics)

def align(r,folder,path,idx,start,end,threads):
    proof=folder/f'{idx}.json'
    out=folder/f'{idx}.bin'
    preexisting=(folder/'trim.json').is_file()
    inputs,meta=trim(r,folder,path,start,end)
    if not preexisting:
        log('trim verified, leaving alignment to next invocation')
        return
    n=meta['post']['total_reads']//2
    units=[];files=[];offset=0
    while offset<n:
        prefix=folder/f'{idx}_{offset}'
        sub=prefix.with_suffix('.json')
        data=prefix.with_suffix('.bin')
        if sub.exists():
            note=json.loads(sub.read_text())
            assert note['offset']==offset and note['sha']==hash_file(data) and note['number']==note['all_pairs']>0
        else:
            # Limit a single call to about five minutes per thread. Offset records allow a changed
            # thread count on a later invocation without skipping or duplicating a read.
            number=min(n-offset,750000*threads)
            note=batch(inputs,folder,data,offset,number,threads)
            save(sub,note)
            log('unit verified',r.accession,idx,note)
            if offset+number<n:return
        units.append(note);files.append(data)
        offset+=note['number']
    assert n==offset
    metrics={k:sum(x[k] for x in units) for k in METRICS}
    with out.open('wb') as dest:
        for f in files:
            with f.open('rb') as h:shutil.copyfileobj(h,dest)
    assert out.stat().st_size==metrics['autosomes']*DT.itemsize and 2*metrics['all_pairs']==meta['post']['total_reads']
    record=dict(accession=r.accession,stage=r.stage,part=idx,trim=meta,sha=hash_file(out),units=units,**metrics)
    save(proof,record)
    cleanup(folder,idx)
    log('part verified',idx,metrics)
    for f in files:f.unlink()

def cleanup(folder,idx):
    temp=folder/'trim.json'
    if not temp.exists():return
    proof=json.loads((folder/f'{idx}.json').read_text())
    assert proof['trim']==json.loads(temp.read_text())
    for k in [1,2]:
        fq=folder/f'trim{k}.fastq.gz'
        if fq.exists():fq.unlink()
    temp.unlink()

def pack(r,folder,path):
    chunks=[]
    files=[]
    for index,start,end in ranges(r):
        meta=json.loads((folder/f'{index}.json').read_text())
        source=folder/f'{index}.bin'
        assert meta['trim']['bounds']==[start,end] and meta['accession']==r.accession
        assert meta['sha']==hash_file(source)
        chunks.append(meta)
        files.append(source)
    metric={k:sum(t[k] for t in chunks) for k in METRICS}
    assert sum(t['trim']['pre']['total_reads'] for t in chunks)==2*r.reads
    assert sum(t['trim']['pre']['total_bases'] for t in chunks)==r.bases
    assert sum(t['trim']['post']['total_reads'] for t in chunks)==2*metric['all_pairs']
    assert 0<metric['mapq30']<=metric['autosomes']<=metric['proper']<=metric['all_pairs']<=r.reads
    raw=np.concatenate([np.fromfile(f,DT) for f in files])
    assert len(raw)==metric['autosomes'] and int((raw['mapq']>=30).sum())==metric['mapq30']
    assert (raw['ch']>=1).all() and (raw['ch']<=19).all()
    assert (raw['left']+raw['span']<=np.array([0]+[LENGTHS[c] for c in AUTO])[raw['ch']]).all()
    order=np.lexsort(tuple(raw[k] for k in ['fwd_r1','mapq','span','left','ch']))
    data=raw[order]
    dest=NORMAL/(r.accession+'.parquet')
    pq.write_table(pa.table({k:data[k] for k in ['ch','left','span','mapq','fwd_r1']}),dest,compression='zstd',
                   use_dictionary=['ch','span','mapq','fwd_r1'])
    assert pq.ParquetFile(dest).metadata.num_rows==len(data)
    summary=dict(accession=r.accession,label=r.label,age=r.stage,rep=r.rep,source_md5=r.md5,input_pairs=r.reads,
                 sha=hash_file(dest),bytes=dest.stat().st_size,median_span=float(np.median(data['span'])),**metric)
    save(TAB/(r.accession+'_parmar_parts.json'),chunks)
    save(TAB/(r.accession+'_parmar.json'),summary)
    log('complete',summary)
    for f in [*files,path]:f.unlink()

def step(threads):
    assert sys.byteorder=='little' and 1<=threads<=4
    assert hash_file(SOURCE)=='5f1fa947f02b0f67c06aeedf402e30d8511ef181cb89c5c3cabb2b8d9deed9cc'
    log('reader',hash_file(PACK),'settings',threads,CHUNK_SIZE)
    roster=read(ROW)
    assert len(roster)==4
    summary=[]
    for r in roster.itertuples(index=False):
        success=TAB/(r.accession+'_parmar.json')
        if success.exists():
            z=json.loads(success.read_text())
            assert z['source_md5']==r.md5 and z['label']==r.label and z['bytes']==(NORMAL/(r.accession+'.parquet')).stat().st_size
            summary.append(z)
            continue
        folder,path=resolve(r)
        # A complete 3M-pair extraction plus trimmed mates uses less than 3 GiB.
        # The archive download itself has a separate, larger space requirement.
        free=shutil.disk_usage(folder).free
        log('normal step free bytes',free)
        # During closeout only an already trimmed chunk may use this lower
        # guard. At most 3M 12-byte pairs plus a copy are written (< 72 MB).
        limited=(TAB.parent/'logs/closeout_limits.tsv').is_file()
        floor=51 if limited and (folder/'trim.json').is_file() else 54
        if free<=floor*1024**3:raise RuntimeError('disk space')
        proof=folder/'source.json'
        if not proof.exists():
            fetch(r)
            return False
        src=json.loads(proof.read_text())
        assert src['md5']==r.md5 and path.stat().st_size==r.size and src['mtime']==path.stat().st_mtime_ns
        for index,start,end in ranges(r):
            if not (folder/f'{index}.json').exists():
                log('next chunk',r.accession,index,start,end)
                align(r,folder,path,index,start,end,threads)
                return False
            if (folder/'trim.json').exists() and json.loads((folder/'trim.json').read_text())['bounds']==[start,end]:
                cleanup(folder,index)
        pack(r,folder,path)
        return False
    for z in summary:
        assert hash_file(NORMAL/(z['accession']+'.parquet'))==z['sha']
    write(pd.DataFrame(summary),TAB/'parmar_complete.tsv')
    return True

if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('--threads',type=int,required=True)
    args=ap.parse_args()
    print('finished' if step(args.threads) else 'more',flush=True)
