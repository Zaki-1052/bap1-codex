# investigations/tet_reference/code/public_sra.py
"""Stage one public normalized archive, verifying byte ranges and NCBI MD5."""
from panels import U
from grid import *
import argparse, concurrent.futures, shutil, time, urllib.request
import xml.etree.ElementTree as ET
TMP=W/'scratch/tet_reference'
ACCESSIONS=[f'SRR13665{i}' for i in (291,292,297,298,299,300)]
URL="https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=sra&id="+','.join(ACCESSIONS)+"&retmode=xml"

def manifest():
    f=U/'run.xml'
    if not f.exists():
        with urllib.request.urlopen(URL,timeout=90) as h:f.write_bytes(h.read())
    rows=[]
    for run in ET.parse(f).iter('RUN'):
        acc=run.get('accession')
        refs=[s.attrib for s in run.iter('SRAFile') if s.get('semantic_name')=='SRA Normalized']
        assert len(refs)==1
        x=refs[0]
        assert x['url']==f'https://sra-pub-run-odp.s3.amazonaws.com/sra/{acc}/{acc}'
        inputs=[s.get('filename') for s in run.iter('SRAFile') if s.get('supertype')=='Original']
        rows.append(dict(run=acc,url=x['url'],size=int(x['size']),md5=x['md5'],original='|'.join(sorted(inputs)),spots=int(run.get('total_spots'))))
    d=pd.DataFrame(rows)
    assert sorted(d.run)==ACCESSIONS
    q=d.merge(read(U/'accession.tsv'),left_on='run',right_on='run_accession')
    assert (q.read_count==q.spots).all()
    q['cycles']=q.base_count/(2*q.spots)
    assert q.cycles.isin([76,151]).all()
    return q.set_index('run')

def fetch(run,workers):
    s=manifest().loc[run]
    target=TMP/(run+'.sra')
    chunks=TMP/(run+'_chunks')
    chunks.mkdir(exist_ok=True)
    remaining=int(s['size'])
    length=128_000_000
    print(run,s.to_dict(),flush=True)
    if not target.exists():
        if shutil.disk_usage(TMP).free-remaining<50*2**30:raise RuntimeError('reserve workspace')
        target.touch(exist_ok=False)
    fd=os.open(target,os.O_RDWR)
    def piece(start):
        end=min(start+length,remaining)-1
        done=chunks/str(start)
        if done.exists():return
        offset=start
        for tries in range(12):
            try:
                req=urllib.request.Request(s.url,headers={'Range':f'bytes={offset}-{end}'})
                with urllib.request.urlopen(req,timeout=90) as resp:
                    assert resp.status==206 and resp.headers.get('Content-Range')==f'bytes {offset}-{end}/{remaining}'
                    while data:=resp.read(2**20):
                        assert os.pwrite(fd,data,offset)==len(data)
                        offset+=len(data)
                if offset!=end+1:raise IOError(f'incomplete {offset} of {end+1}')
                done.touch()
                print(time.ctime(),start,end,flush=True)
                return
            except Exception as exc:
                print('retry',offset,repr(exc),flush=True)
                if tries==11:raise
                time.sleep(4+tries)
    try:
        with concurrent.futures.ThreadPoolExecutor(workers) as pool:
            list(pool.map(piece,range(0,remaining,length)))
    finally:os.close(fd)
    assert target.stat().st_size==remaining
    with open(target,'rb') as f:got=hashlib.file_digest(f,'md5').hexdigest()
    if got!=s.md5:raise ValueError((target,got,s.md5))
    print('MD5 verified',got,remaining,time.ctime(),flush=True)

if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('run',choices=ACCESSIONS+['manifest'])
    ap.add_argument('--workers',default=3,type=int)
    args=ap.parse_args()
    if args.run=='manifest':write(manifest().reset_index(),O/'ncbi_runs.tsv')
    else:fetch(args.run,args.workers)
