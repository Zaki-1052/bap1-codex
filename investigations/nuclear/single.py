# investigations/nuclear/single.py
"""Requantify the older normal whole-cerebellum acetylation series on mm10."""
from run_inventory import *
import json,shlex,shutil,sys
from datetime import datetime,timezone
import pyarrow as pa,pyarrow.parquet as pq
from argparse import ArgumentParser
KEEP=CACHE/'single'
TEMP=W/'scratch/nuclear'
BIN=Path(os.environ['MARINER'])/'bin'
os.environ['PATH']=str(BIN)+':'+os.environ['PATH']
INDEX=Path(os.environ.get('MM10_INDEX','/home/ubuntu/cutruntools/assemblies/chrom.mm10/mm10'))
READ=np.dtype(dict(names=['start','span','ch','mapq','reverse'],formats=['<u4','<u2','u1','u1','u1'],
                   offsets=[0,4,6,7,8],itemsize=12))
pa.set_cpu_count(1);pa.set_io_thread_count(1)
def note(*args):
    print(datetime.now(timezone.utc).isoformat(),*args,flush=True)
def obtain():
    src=W/'downloads/geo/GSE60731.soft'
    assert 'PRJNA259371' in src.read_text()
    f=get(URL,'frank_runs.tsv',b'run_accession',dict(accession='PRJNA259371',result='read_run',format='tsv',fields=COLUMNS))
    x=read(f)
    st=R/'investigations/development/results/GSE60731_samples.tsv'
    s=read(st)
    s['experiment_accession']=s.relation.str.extract('term=(SRX[0-9]+)')
    v=x.merge(s,on='experiment_accession',validate='one_to_one')
    assert len(s)==len(x)==len(v)==63
    k=v[v.title.str.contains('H3K27ac',case=False)].copy()
    assert set(k['sample'])=={f'GSM{j}' for j in range(2257519,2257523)} and k.library_layout.eq('SINGLE').all()
    k['age']=k.title.str.extract(r'^(P[0-9]+)')
    k['rep']=k.title.str[-1].astype(int)
    assert (k.groupby('age').size()==2).all() and set(k.age)=={'P7','P60'}
    assert (k.base_count/k.read_count).isin([50,51]).all()
    k=k.sort_values(['rep','age'])
    write(k,TAB/'frank_h3k27ac_runs.tsv')
    note('archive',hash_file(f),'samples',hash_file(st),requests_log[-1]['url'])
    return k

def align(q,threads):
    key=q.run_accession
    fq=TEMP/(key+'.fastq.gz')
    path=KEEP/(key+'.parquet')
    rec=KEEP/(key+'.json')
    raw=TEMP/(key+'.bin')
    if rec.is_file():
        r=json.loads(rec.read_text())
        assert r['sha256']==hash_file(path) and r['fq_md5']==q.fastq_md5
        note('verified prior read file',key)
        return r
    assert q.fastq_ftp.startswith('ftp.sra.ebi.ac.uk/') and q.fastq_ftp.endswith('/'+fq.name)
    assert shutil.disk_usage(KEEP).free>70*1024**3
    if not fq.is_file() or fq.stat().st_size!=int(q.fastq_bytes):
        url='https://'+q.fastq_ftp
        note('download',url)
        # Automatic curl retries can report success on a partially resumed file.
        # Request explicit byte intervals and check progress and the server's range.
        size=int(q.fastq_bytes)
        failures=0
        with requests.Session() as client:
            while True:
                old=fq.stat().st_size if fq.exists() else 0
                assert old<=size
                if old==size:break
                end=min(size,old+64*1024*1024)-1
                try:
                    headers={'Range':f'bytes={old}-{end}', 'Accept-Encoding':'identity'}
                    with client.get(url,headers=headers,timeout=(30,90),stream=True) as response:
                        response.raise_for_status()
                        assert response.status_code==206
                        assert response.headers['Content-Range']==f'bytes {old}-{end}/{size}'
                        assert int(response.headers['Content-Length'])==end-old+1
                        with fq.open('ab') as stream:
                            for piece in response.iter_content(256*1024):
                                if piece:stream.write(piece)
                    assert fq.stat().st_size==end+1
                    failures=0
                    note('complete interval',key,old,end,size)
                except requests.RequestException as err:
                    failures+=1
                    note('transfer interrupted',key,failures,str(err)[:360])
                    if failures>=7:raise
                    time.sleep(min(30,2**failures))
    with fq.open('rb') as handle:digest=hashlib.file_digest(handle,'md5').hexdigest()
    assert digest==q.fastq_md5 and fq.stat().st_size==int(q.fastq_bytes)
    note('verified',key,fq.stat().st_size,digest)
    cmd=list(map(str,[BIN/'bowtie2','--end-to-end','--sensitive','--seed',311,'--phred33','-p',threads,'-x',INDEX,'-U',fq]))
    note(shlex.join(cmd))
    proc=subprocess.Popen(cmd,stdout=subprocess.PIPE,cwd=TEMP)
    try:
        with raw.open('wb') as h:
            status=subprocess.run([KEEP/'single'],stdin=proc.stdout,stdout=h,stderr=subprocess.PIPE,cwd=TEMP)
    finally:
        proc.stdout.close()
        rc=proc.wait()
    note('statuses',rc,status.returncode,status.stderr.decode()[-240:])
    if rc:raise RuntimeError('alignment exit '+str(rc))
    status.check_returncode()
    n,bases,m,total,q30=map(int,status.stderr.decode().split())
    assert n==q.read_count and bases==q.base_count
    a=np.fromfile(raw,READ)
    assert len(a)==total and np.sum(a['mapq']>=30)==q30 and a['reverse'].max()==1
    assert np.all(a['start']+a['span']<=np.array([0]+[LENGTHS[c] for c in AUTO])[a['ch']])
    order=np.lexsort((a['mapq'],a['reverse'],a['start'],a['ch']))
    pq.write_table(pa.table({name:a[name][order] for name in READ.names}),path,compression='zstd',
                   use_dictionary=['ch','span','mapq','reverse'])
    assert pq.ParquetFile(path).metadata.num_rows==total
    r=dict(accession=key,age=q.age,rep=q.rep,reads=n,bases=bases,mapped=m,autosomal=total,mapq30=q30,
           bytes=path.stat().st_size,sha256=hash_file(path),fq_md5=q.fastq_md5)
    tmp=rec.with_suffix('.partial');tmp.write_text(json.dumps(r,indent=2)+'\n');tmp.replace(rec)
    note('complete',r)
    fq.unlink();raw.unlink()
    return r
if __name__=='__main__':
    p=ArgumentParser()
    p.add_argument('--threads',type=int,default=3)
    args=p.parse_args()
    assert 1<=args.threads<=8 and sys.byteorder=='little'
    note('parser sha256',hash_file(KEEP/'single'))
    subprocess.run([BIN/'bowtie2','--version'],check=True)
    meta=obtain()
    write(pd.DataFrame([align(q,args.threads) for q in meta.itertuples()]),TAB/'frank_realignments.tsv')

