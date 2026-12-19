# investigations/polycomb/code/conway_reads.py
"""Select reproducible blocks of complete paired spots from the mouse ESC archives."""
from conway_manifest import *
from conway_paths import PROFILE, PRODUCTS, RUN_TEMP, REFERENCE_FILE, mouse_index
BASE_DIR=RUN_TEMP
from checkpoint_me3 import BIN,INDEX,cmdline,log,save
from parmar_metadata import vdb,config
import subprocess,sys,hashlib,shutil,json,gzip,argparse

STRATA=16
READ_DATA=PRODUCTS/'read_meta'
READ_DATA.mkdir(exist_ok=True)
SAMPLES=read(ROSTER)
assert len(SAMPLES)==61 and SAMPLES.gsm.is_unique

def ranges(r):
    # Equal-sized strata to within one spot. Pick a uniformly random circular block
    # in each stratum and expand any wrapped block to two intervals for vdb-dump.
    assert READS%STRATA==0
    block=READS//STRATA
    breaks=np.linspace(0,r.read_count,STRATA+1,dtype='int64')
    rng=np.random.default_rng([SEED,int(r.run_accession[3:])])
    chosen=[]
    for j,(before,last) in enumerate(zip(breaks[:-1],breaks[1:])):
        start=int(before)+1;last=int(last)
        assert last-start+1>=block
        left=int(rng.integers(start,last+1))
        right=left+block-1
        if right>last:
            chosen.append([j,start,start+(right-last)-1])
            right=last
        chosen.append([j,left,right])
    assert sum(end-beg+1 for _,beg,end in chosen)==READS
    assert all(a[2]<b[1] for a,b in zip(chosen[:-1],chosen[1:]))
    assert chosen[0][1]>=1 and chosen[-1][2]<=r.read_count
    return chosen

def directory(r):
    q=BASE_DIR/r.run_accession
    q.mkdir(exist_ok=True)
    return q

def archive(r):
    q=directory(r)
    path=q/(r.run_accession+'.sra')
    proof=q/'source.json'
    if proof.is_file():
        old=json.loads(proof.read_text())
        assert old['md5']==r.md5 and old['size']==path.stat().st_size==r.bytes and old['mtime']==path.stat().st_mtime_ns
        return path
    if shutil.disk_usage(q).free<r.bytes+(58 if PROFILE=='full' else 61)*1024**3:raise RuntimeError('protect space')
    for i in range(4):
        if path.exists() and path.stat().st_size==r.bytes:break
        if path.exists():assert path.stat().st_size<r.bytes
        cmd=['curl','--silent','--show-error','--location','--fail','--connect-timeout','25',
             '--retry','3','--max-time','1100','--continue-at','-','-o',path,r.archive]
        status=subprocess.run(cmdline(cmd)).returncode
        if status==0:break
        log('transfer failed',path,status)
        if status not in [18,28,56] or i==3:raise subprocess.CalledProcessError(status,cmd)
    with path.open('rb') as h:md5=hashlib.file_digest(h,'md5').hexdigest()
    log(path.name,path.stat().st_size,md5)
    assert path.stat().st_size==r.bytes and md5==r.md5
    subprocess.run(vdb('vdb-validate',[path]),check=True,cwd=q,env=config(q))
    save(proof,dict(md5=md5,size=r.bytes,mtime=path.stat().st_mtime_ns))
    return path

def probe(r):
    path=archive(r)
    q=directory(r)
    for args in [('--format','fastq1'),('--format','tab','--columns','READ_LEN,READ_TYPE,READ_FILTER')]:
        cmd=vdb('vdb-dump',[path,'--disable-multithreading','--rows','1-2,501-503,20000-20002',*args])
        reads=subprocess.run(cmd,cwd=q,env=config(q),capture_output=True,text=True,check=True).stdout
        if args[-1]=='fastq1':
            v=reads.splitlines()
            assert len(v)==2*8*4
            print([(v[j].split()[0],len(v[j+1]),len(v[j+3])) for j in range(0,len(v),4)])
        else:print(reads)
    print('selected ranges',ranges(r))

def selected(r,record=False):
    archive_path=archive(r)
    dest=directory(r)
    segments=ranges(r)
    limits=','.join(f'{a}-{b}' for _,a,b in segments)
    cmd=vdb('vdb-dump',[archive_path,'--disable-multithreading','--rows',limits,'--format','fastq1'])
    output=[dest/f'selected{i}.fq' for i in [1,2]]
    proc=subprocess.Popen(cmd,cwd=dest,env=config(dest),stdout=subprocess.PIPE,bufsize=2**21)
    n=bases=0
    lengths=Counter()
    try:
        src=proc.stdout
        prefix=('@'+archive_path.name+'.').encode()
        with output[0].open('wb') as first,output[1].open('wb') as second:
            for k,a,b in segments:
                for idx in range(a,b+1):
                    ident=str(idx).encode()
                    for mate,handle in [(b'1',first),(b'2',second)]:
                        head=src.readline().split(b' ',1)[0]
                        seq=src.readline()
                        sep=src.readline()
                        qual=src.readline()
                        if head!=prefix+ident+b'.'+mate:
                            raise RuntimeError(('spot mismatch',r.run_accession,idx,head))
                        assert sep.startswith(b'+') and len(seq)==len(qual)>1 and qual.endswith(b'\n')
                        handle.write(b'@'+ident+b'/'+mate+b'\n'+seq+b'+\n'+qual)
                        bases+=len(seq)-1
                        # Bound raw + trimmed mates even for unexpected read lengths.
                        # The archive averages about 100 bases per spot, both mates.
                        if bases>400_000_000:raise ValueError('Unexpected total selected sequence length')
                        if len(seq)<=53:lengths[len(seq)-1]+=1
                    n+=1
            if src.readline():raise RuntimeError('extra spots')
    finally:
        src.close()
        status=proc.wait()
        log('vdb-dump status',status,'read pairs',n,'bases',bases)
    assert status==0 and n==READS and bases<=r.base_count
    meta=dict(run=r.run_accession,seed=SEED,strata=STRATA,n=n,bases=bases,read_lengths_52nt_and_under=dict(lengths),
              numpy=np.__version__,md5=r.md5,ranges=segments,selected=[hash_file(f) for f in output])
    if record:save(dest/'selected.json',meta)
    log(r.run_accession,'selected hashes',meta['selected'])
    return output,meta

def trim(r):
    dest=directory(r)
    out=[dest/f'trim{i}.fq' for i in [1,2]]
    proof=READ_DATA/(r.run_accession+'_trim.json')
    if proof.is_file():
        report=json.loads(proof.read_text())
        assert report['md5']==r.md5 and report['ranges']==ranges(r) and report['trimmed']==[hash_file(f) for f in out]
        return out,report
    if shutil.disk_usage(dest).free<(57 if PROFILE=='full' else 62)*1024**3:raise RuntimeError('protect space')
    inp,data=selected(r)
    cmd=[BIN/'fastp','-i',inp[0],'-I',inp[1],'-o',out[0],'-O',out[1],'--thread','1',
         '--detect_adapter_for_pe','--trim_poly_g','--length_required','20','--json',dest/'fastp.json','--html',dest/'fastp.html']
    subprocess.run(cmdline(cmd),check=True,cwd=dest,env=config(dest))
    item=json.loads((dest/'fastp.json').read_text())
    before=item['summary']['before_filtering'];after=item['summary']['after_filtering']
    assert before['total_reads']==2*READS and before['total_bases']==data['bases']
    assert after['total_reads']%2==0 and 0<after['total_reads']<=before['total_reads']
    report=dict(**data,trimmed=[hash_file(f) for f in out],after_pairs=after['total_reads']//2,summary=item['summary'],
                filtering=item['filtering_result'],duplication=item['duplication'])
    if PROFILE=='full' and r.step<2:
        first=json.loads((SRC/'read_meta'/(r.run_accession+'_trim.json')).read_text())
        for field in ['run','md5','ranges','selected','trimmed','n','after_pairs','bases']:
            assert first[field]==report[field],(r.run_accession,field,'pair set changed')
        log('same selected and trimmed mates under both references',r.run_accession)
    save(proof,report)
    log(r.run_accession,'trimmed',report['after_pairs'],report['trimmed'])
    for t in [*inp,dest/'fastp.json',dest/'fastp.html',dest/(r.run_accession+'.sra')]:t.unlink()
    return out,report

if __name__=='__main__':
    a=argparse.ArgumentParser()
    a.add_argument('action',choices=['probe','sample','trim'])
    a.add_argument('--index',type=int,default=0)
    args=a.parse_args()
    row=list(SAMPLES.itertuples(index=False))[args.index]
    if args.action=='probe':probe(row)
    elif args.action=='sample':selected(row,record=True)
    else:trim(row)
