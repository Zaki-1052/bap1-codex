# investigations/polycomb/code/shipman_archive.py
"""Verify a more reliable public SRA mirror against the serialized ENA sample."""
from shipman_input import *
from xml.etree import ElementTree

WORKING=SCRATCH/'sra-cli'
TOOLKIT=os.environ.get('TE_ANALYSIS','/home/ubuntu/miniconda3/envs/te_analysis')
WORKING.mkdir(exist_ok=True)

def route(r):
    item=STUDY/'shipman_sra.xml'
    matches=[x for x in ElementTree.parse(item).iter('RUN') if x.get('accession')==r.accession]
    assert len(matches)==1 and int(matches[0].get('total_spots'))==r.reads
    assert int(matches[0].get('total_bases'))==r.bases
    name=r.accession
    source=[f for f in matches[0].iter('SRAFile') if f.get('semantic_name')=='SRA Normalized']
    assert len(source)==1 and source[0].get('cluster')=='public' and source[0].get('filename')==name
    obj=source[0]
    url=obj.get('url')
    assert url==f'https://sra-pub-run-odp.s3.amazonaws.com/sra/{name}/{name}'
    return url,int(obj.get('size')),obj.get('md5')

def get(r):
    url,n,md5=route(r)
    if shutil.disk_usage(WORKING).free<n+60*1024**3:raise RuntimeError('protect free space')
    path=WORKING/(r.accession+'.sra')
    for j in range(4):
        if path.exists() and path.stat().st_size==n:break
        cmd=['curl','--fail','--location','--silent','--show-error','--retry','3','--connect-timeout','30',
                '--max-time','900','--continue-at','-','--output',path,url]
        status=subprocess.run(cmdline(cmd)).returncode
        if status==0:break
        if status not in (18,28,56) or j==3:raise subprocess.CalledProcessError(status,cmd)
        log('interrupted transfer',status,path)
    with path.open('rb') as h:
        actual=hashlib.file_digest(h,'md5').hexdigest()
    log(path,path.stat().st_size,actual)
    assert path.stat().st_size==n and md5==actual
    return path

def tool(path,*args):
    env=os.environ.copy()
    env['HOME']=str(WORKING)
    env['NCBI_SETTINGS']=str(WORKING/'user-settings.mkfg')
    cmd=['conda','run','--prefix',TOOLKIT,'--no-capture-output','vdb-dump',str(path),'--disable-multithreading',*args]
    return cmdline(cmd),env

def inspect():
    r=next(read(TAB/'shipman_read_sources.tsv').itertuples(index=False))
    path=get(r)
    for args in [('--rows','1-3','--format','fastq1'),('--rows','1-3','--format','tab','--columns','READ_LEN,READ_TYPE,READ_FILTER')]:
        cmd,env=tool(path,*args)
        report=subprocess.run(cmd,env=env,cwd=WORKING,check=True,stdout=subprocess.PIPE)
        print(report.stdout.decode())


def draw(r,validation=False):
    """Reconstitute the same selected FASTQ bytes from SRA's normalized paired spots."""
    path=get(r)
    cmd,env=tool(path,'--format','fastq1')
    rng=np.random.default_rng([SEED,int(r.accession[3:])])
    chosen=np.zeros(r.reads,dtype=bool)
    chosen[rng.choice(r.reads,TARGET,replace=False)]=True
    prefix=WORKING if validation else DEST
    names=[prefix/f'{r.accession}_selected_{k}.fastq' for k in (1,2)]
    p=subprocess.Popen(cmd,env=env,cwd=WORKING,stdout=subprocess.PIPE,bufsize=4096*1024)
    count=bases=0
    expected=('@'+path.name+'.').encode()
    buf=p.stdout
    try:
        with names[0].open('wb') as a,names[1].open('wb') as b:
            for i,use in enumerate(chosen,1):
                if i%5000000==0:log('spots',i,'pairs kept',count)
                for j,handle in [(1,a),(2,b)]:
                    name=buf.readline()
                    seq=buf.readline()
                    info=buf.readline()
                    qual=buf.readline()
                    assert len(seq)==len(qual)>1 and info[0]==43 and name[0]==64
                    bases+=len(seq)-1
                    if not use:continue
                    assert name.split(b' ',1)[0]==expected+f'{i}.{j}'.encode(),(name,i,j)
                    handle.write(f'@{r.accession}.{i}/{j}\n'.encode()+seq+b'+\n'+qual)
                count+=int(use)
            assert buf.readline()==b''
    finally:
        buf.close()
        status=p.wait()
        log('vdb-dump return',status)
    assert status==0 and bases==r.bases and count==TARGET
    rec=dict(accession=r.accession,n=r.reads,count=count,base_seed=SEED,numpy=np.__version__,route='SRA Normalized',
           mask_sha=hashlib.sha256(chosen.tobytes()).hexdigest(),files=[hash_file(f) for f in names],sra_md5=route(r)[2])
    log(rec)
    target=STUDY/(r.accession+'_draw.json')
    if validation:
        orig=json.loads(target.read_text())
        for k in ('n','count','base_seed','mask_sha','files'):
            assert orig[k]==rec[k],(k,orig[k],rec[k])
        proof=STUDY/(r.accession+'_crosscheck.json')
        proof.write_text(json.dumps(rec,indent=2))
        for f in names:f.unlink()
    else:
        if target.exists():raise RuntimeError('Refusing to overwrite a previous sample.')
        tmp=target.with_suffix('.partial')
        tmp.write_text(json.dumps(rec,indent=2));tmp.replace(target)
    path.unlink()
    log('verified selected pairs',r.accession)

def proceed():
    d=read(TAB/'shipman_read_sources.tsv')
    first=d.accession.iloc[0]
    check=json.loads((STUDY/(first+'_crosscheck.json')).read_text())
    initial=json.loads((STUDY/(first+'_draw.json')).read_text())
    assert check['files']==initial['files'] and check['count']==TARGET
    for r in d.itertuples(index=False):
        if not (STUDY/(r.accession+'_pairs.json')).exists():
            if (STUDY/(r.accession+'_draw.json')).exists():align(r)
            else:draw(r)
            return False
    return advance()

if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('stage',choices=['probe','verify','step'])
    a=ap.parse_args()
    if a.stage=='probe':inspect()
    elif a.stage=='verify':draw(next(read(TAB/'shipman_read_sources.tsv').itertuples(index=False)),validation=True)
    else:print('finished' if proceed() else 'more',flush=True)
