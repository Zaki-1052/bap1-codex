# investigations/granule_dna/raw.py
"""Re-estimate CG modification on an audited genomic subset from the public SRA.

Process disjoint ranges and retain the public spot numbers, command,
checksums and coverage diagnostics. Workers read a single shared reference.
"""
from catalog import *
from argparse import ArgumentParser
from concurrent.futures import ThreadPoolExecutor
import shlex,shutil,resource,subprocess,ctypes,json,time,threading
from datetime import datetime,timezone

VDB=['/home/ubuntu/miniconda3/bin/conda','run','--no-capture-output','--prefix',
     '/home/ubuntu/miniconda3/envs/te_analysis','vdb-dump']
ENGINE=KEEP/'oriented.so'
MAP=R/'investigations/tet_reference/code'
INDEX=W/'retained/tet_reference/unique40.bin'
FILES=KEEP/'blocks'
DRAWS=8_000_000
EXAMPLE=16384
LOCK=threading.Lock()


def status(*args):
    with LOCK:print(datetime.now(timezone.utc).isoformat(),*args,flush=True)


def identities():
    inputs=[ENGINE,MAP/'full_map.cpp',MAP/'map40.cpp',HERE/'oriented.cpp',FA,INDEX,TAB/'runs.tsv',Path(__file__)]
    ref={k.name:hash_file(k) for k in inputs}
    assert ref['mm10.fa']=='9c982cc90bf5304f642877fbd351510fe127cf9df54dcd4c576e5c2736f5c384'
    assert ref['unique40.bin']=='1b6a99a2b9b51fee2ece00b4f4de253b892d5979f457061188ae086d72d3af80'
    return ref


def initialize():
    engine=ctypes.CDLL(str(ENGINE))
    engine.load_reference.argtypes=[ctypes.c_char_p,ctypes.c_char_p]
    engine.load_reference.restype=None
    engine.analyze.argtypes=[ctypes.c_int,ctypes.c_int,ctypes.c_int,ctypes.c_char_p,ctypes.c_int]
    engine.analyze.restype=ctypes.c_int
    engine.load_reference(os.fsencode(FA),os.fsencode(INDEX))
    return engine


def jobs(tag):
    runs=read(TAB/'runs.tsv')
    assert list(runs.run)==SRA and runs.cycles.eq(151).all()
    assert runs.archive.eq('https://sra-pub-run-odp.s3.amazonaws.com/sra/'+runs.run+'/'+runs.run).all()
    x=runs.sort_values(['channel','stage','run'],ascending=[True,False,True])
    for block in range(int(np.ceil(runs.spots.max()/DRAWS))):
        for row in x.itertuples():
            if tag=='probe' and block>0:continue
            if tag in ['BS','OxBS'] and row.channel!=tag:continue
            first=1+DRAWS*block
            last=min(first+DRAWS-1,int(row.spots))
            if last<first:continue
            yield row,first,last


def locate(run,first):
    return FILES/run/str(first)


def batch(run,first,last):
    return [*VDB,run.archive,'-T','SEQUENCE','-f','tab','-I','-R',str(first)+'-'+str(last),
            '-C','READ,(INSDC:quality:text:phred_33)QUALITY','--output-buffer-size','8388608',
            '--disable-multithreading']


def read_check(where,expected,hashes=True):
    doc=json.loads((where/'receipt.json').read_text())
    assert doc['spec']==expected and where==locate(expected['run'],expected['first'])
    assert set(doc['events'])==set(AUTO)
    if hashes:
        for p,e in doc['parts'].items():assert hash_file(where/p)==e
    return doc


def collect(job,engine,refs):
    r,first,last=job
    target=locate(r.run,first)
    target.mkdir(parents=True,exist_ok=True)
    request=batch(r,first,last)
    count=EXAMPLE if first==1 else 0
    spec=dict(run=r.run,first=first,last=last,example=count,cmd=request,archive_md5=r.md5,refs=refs)
    receipt=target/'receipt.json'
    if receipt.exists():
        doc=read_check(target,spec)
        status('checked',r.run,first,last)
        return doc
    workspace=TMP/r.run/str(first)
    workspace.mkdir(exist_ok=True,parents=True)
    env=dict(os.environ,HOME=str(workspace),NCBI_SETTINGS=str(workspace/'settings'),TMPDIR=str(workspace))
    if shutil.disk_usage(W).free/2**30<48:raise RuntimeError('Check scratch reserve')
    t=time.monotonic()
    for i in range(4):
        status('stream',i,shlex.join(request),'|',ENGINE,'analyze',first,last,target,count)
        handle=subprocess.Popen(request,stdout=subprocess.PIPE,cwd=workspace,env=env)
        try:
            ret=engine.analyze(handle.stdout.fileno(),first,last,os.fsencode(target),count)
        finally:
            handle.stdout.close()
            code=handle.wait()
        status('exit',r.run,first,code,ret,'elapsed',round(time.monotonic()-t,1))
        if code==0 and ret==0:break
        if code==0 or i==3:raise RuntimeError((r.run,first,code,ret))
        time.sleep(5+5*i)
    qc=read(target/'qc.tsv')
    assert qc.pairs.eq(last-first+1).all() and len(qc)==8
    assert not qc.duplicated(['mate','block']).any()
    assert (qc.paired<=qc.exact).all() and (qc.exact<=qc.centered).all()
    assert qc.paired.sum()>=qc.events.iat[0] and qc.measured.iat[0]<=qc.events.iat[0]
    assert qc.disagree.iat[0]<=qc.overlap.iat[0] and qc.events.nunique()==1
    with open(target/'probe.tab','rb') as raw:
        assert sum(1 for line in raw)==count
    sizes={};digests={f:hash_file(target/f) for f in ['qc.tsv','probe.tab','crosscheck.tsv']}
    for c in AUTO:
        name=c+'.ev'
        f=target/name
        v=np.fromfile(f,dtype='<u8')
        assert len(v)*8==f.stat().st_size
        if len(v):
            position=(v>>32)
            length=(v>>11)&1023
            offset=(v>>21)&1023
            assert np.max(position)+1<LENGTHS[c] and ((length>=74)&(length<=1000)).all()
            assert (offset<length).all() and ((v&127)>=20).all()
        sizes[c]=len(v)
        digests[name]=hash_file(f)
    assert sum(sizes.values())==qc.events.iat[0] and sum(sizes.values())>0
    doc=dict(spec=spec,parts=digests,events=sizes,qc=qc.to_dict('records'))
    part=receipt.with_suffix('.part')
    part.write_text(json.dumps(doc,indent=2));part.replace(receipt)
    status('checked new',r.run,first,last,qc.iloc[0,:6].to_dict())
    return doc


def main():
    p=ArgumentParser()
    p.add_argument('stage',choices=['probe','BS','OxBS','all'])
    p.add_argument('--workers',type=int,choices=[1,2,3,4],required=True)
    args=p.parse_args()
    assert sys.byteorder=='little'
    resource.setrlimit(resource.RLIMIT_CORE,(0,0))
    refs=identities()
    status('input files',refs)
    tasks=list(jobs(args.stage))
    assert len({(r.run,first) for r,first,last in tasks})==len(tasks)
    print(args.stage,len(tasks),sum(last-first+1 for r,first,last in tasks),'spots')
    engine=initialize()
    data=[];records=[]
    def analyze(job):return collect(job,engine,refs)
    with ThreadPoolExecutor(max_workers=args.workers) as pool:
        for doc in pool.map(analyze,tasks):
            m=doc['spec']
            key={k:m[k] for k in ['run','first','last']}
            pos=locate(m['run'],m['first'])
            records.append(dict(**key,receipt=hash_file(pos/'receipt.json'),
                         events=sum(doc['events'].values())))
            data.extend(dict(**key,**q) for q in doc['qc'])
    write(pd.DataFrame(records),TAB/f'{args.stage}_ranges.tsv')
    write(pd.DataFrame(data),TAB/f'{args.stage}_counters.tsv')
    status('complete',len(records),sum(q['events'] for q in records))


if __name__=='__main__':main()
