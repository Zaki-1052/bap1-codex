# investigations/sequence/stream.py
"""Multi-block control audit of public EM-seq. No full genomic read download."""
from gu_call import *
from time import monotonic
from datetime import datetime,timezone
from pathlib import Path
import shlex,resource

VDB=['/home/ubuntu/miniconda3/bin/conda','run','--no-capture-output','--prefix',
     '/home/ubuntu/miniconda3/envs/te_analysis','vdb-dump']
PROGRAM=HOME/'stream_controls'
DEST=KEEP/'em_ranges'
SLOTS=['prefix','quarter','half','last_quarter']


def stamp():
    return datetime.now(timezone.utc).isoformat()


def coords(r,slot):
    shift=SLOTS.index(slot)
    k=shift*r.spots//4
    n=2_000_000 if shift==0 else 10_000_000
    assert k+n<r.spots and n<r.spots//4
    return k+1,k+n


def settings(folder):
    folder.mkdir(exist_ok=True,parents=True)
    return dict(os.environ,HOME=str(folder),TMPDIR=str(folder),NCBI_SETTINGS=str(folder/'settings'))


def stage(r,slot):
    first,last=coords(r,slot)
    run=r.run
    base=run+'_'+slot
    root=DEST/base
    root.mkdir(exist_ok=True,parents=True)
    job=CACHE/base
    env=settings(job)
    report=root/'complete.json'
    url=r.archive
    assert url==f'https://sra-pub-run-odp.s3.amazonaws.com/sra/{run}/{run}'
    label=dict(program=hash_file(PROGRAM),reference=hash_file(REF),source=hash_file(Path(__file__)),
               sra_md5=r.md5,sra_url=url,run=run,start=first,end=last,slot=slot)
    if report.exists():
        doc=json.loads(report.read_text())
        assert doc['label']==label
        for tag,value in doc['products'].items():assert hash_file(root/tag)==value
        print('checked',base,flush=True)
        return doc
    if shutil.disk_usage(CACHE).free<53*2**30:raise RuntimeError('inspect workspace reserve')
    source=[*VDB,url,'-T','SEQUENCE','-f','tab','-I','-R',f'{first}-{last}','-C',
            'READ,(INSDC:quality:text:phred_33)QUALITY','--output-buffer-size','8388608','--disable-multithreading']
    scan=list(map(str,[PROGRAM,REF,run,first,last,job/'raw']))
    print(stamp(),shlex.join(source),'|',shlex.join(scan),flush=True)
    toc=monotonic()
    # Retry interrupted reads only, including a confirmed upstream failure
    # followed by the expected incomplete-export exception in the downstream reader.
    for attempt in range(3):
        a=subprocess.Popen(source,stdout=subprocess.PIPE,cwd=job,env=env)
        try:
            b=subprocess.run(scan,stdin=a.stdout,stdout=subprocess.PIPE,text=True,cwd=job,env=env)
        finally:
            a.stdout.close()
            code=a.wait()
        print(stamp(),base,'status',code,b.returncode,'elapsed',round(monotonic()-toc,1),flush=True)
        if code==0 and b.returncode==0:break
        if attempt>=2 or code==0:raise RuntimeError((base,code,b.returncode))
        time.sleep(5*(attempt+1))
    t=read(io.StringIO(b.stdout),names=QC_FIELDS,header=None)
    assert len(t)==4 and t.run.eq(run).all() and t.pairs.eq(last-first+1).all()
    assert not t.duplicated(['name','reverse']).any()
    print(t.to_string(index=False),flush=True)
    arr=read(job/'raw.tsv')
    assert arr.spot.between(first,last).all() and arr.spot.nunique()==t.paired.sum()
    assert (arr.errors<=4).all() and not arr.duplicated(['spot','mate','cycle']).any()
    assert (arr.cycle==np.where(arr.mate==1,arr.offset,arr.length-1-arr.offset)).all()
    assert len((job/'raw.probe').read_bytes().splitlines())==1024
    out=root/'calls.parquet'
    arr.to_parquet(out,index=False,compression='zstd')
    assert arr.equals(pd.read_parquet(out,use_threads=False))
    products={out.name:hash_file(out)}
    for key in ['raw_1.fq','raw_2.fq','raw.probe']:
        (job/key).replace(root/key)
        products[key]=hash_file(root/key)
    logs=dict(label=label,products=products,diagnostic=t.to_dict('records'),n_calls=len(arr),completed=stamp())
    tmp=report.with_suffix('.part')
    tmp.write_text(json.dumps(logs,indent=2)+'\n');tmp.replace(report)
    (job/'raw.tsv').unlink()
    return logs


def main():
    resource.setrlimit(resource.RLIMIT_CORE,(0,0))
    p=argparse.ArgumentParser()
    p.add_argument('--slots',nargs='+',choices=SLOTS,required=True)
    p.add_argument('--material',choices=['all','neurons','cortex'],default='all')
    p.add_argument('--only',nargs='+')
    a=p.parse_args()
    x=read(TAB/'gu_sequencing.tsv')
    priority={'WT':0,'3a1KO':1,'3a1dN':2,'3a2KO':3}
    x=x.assign(order=x.genotype.map(priority)).sort_values(['rep','order','material'],ascending=[True,True,False])
    if a.material!='all':x=x[x.material==a.material]
    if a.only:
        x=x[x.run.isin(a.only)]
        assert len(x)==len(a.only)
    assert x.run.is_unique and len(x)>0
    print('roster',len(x),'blocks',a.slots)
    for slot in a.slots:
        for r in x.itertuples():
            stage(r,slot)


if __name__=='__main__':main()
