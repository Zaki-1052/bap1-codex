# investigations/sequence/em_genome.py
"""Stream the first 8M public spots to an independently prepared mm10 strand-specific reference."""
from stream import *
import sys
from concurrent.futures import ThreadPoolExecutor

PANEL=W/'retained/tet_reference'
INDEX=PANEL/'unique40.bin'
MAP=HOME/'genome'
ROOT=KEEP/'em_genome'
COUNT=8_000_000
SOURCE=R/'investigations/tet_reference/code'


def one_sample(r,refs):
    run=r.run
    assert r.bases==r.spots*302 and COUNT<r.spots
    output=ROOT/run
    output.mkdir(exist_ok=True,parents=True)
    check=output/'complete.json'
    info=dict(sra_url=r.archive,md5=r.md5,spot_count=COUNT,run=run,genome_code=refs)
    if check.exists():
        result=json.loads(check.read_text())
        assert result['input']==info
        for chrom,value in result['sha256'].items():assert hash_file(output/(chrom+'.ev'))==value
        print('verified',run,flush=True)
        return result
    path=CACHE/(run+'_strand')
    env=settings(path)
    if shutil.disk_usage(W).free<53*2**30:raise RuntimeError('Check reserve before extraction')
    address=r.archive
    assert address==f'https://sra-pub-run-odp.s3.amazonaws.com/sra/{run}/{run}'
    source=[*VDB,address,'-T','SEQUENCE','-f','tab','-I','-R',f'1-{COUNT}','-C',
            'READ,(INSDC:quality:text:phred_33)QUALITY','--output-buffer-size','8388608','--disable-multithreading']
    target=list(map(str,[MAP,run,'151',COUNT,FA,INDEX,output]))
    print(stamp(),shlex.join(source),'|',shlex.join(target),flush=True)
    toc=monotonic()
    for j in range(4):
        a=subprocess.Popen(source,stdout=subprocess.PIPE,cwd=path,env=env)
        try:
            b=subprocess.run(target,stdin=a.stdout,cwd=path,env=env)
        finally:
            a.stdout.close()
            status=a.wait()
        print(stamp(),'status',run,status,b.returncode,'elapsed',round(monotonic()-toc,1),flush=True)
        if status==0 and b.returncode==0:break
        if j>=3 or status==0:raise RuntimeError((status,b.returncode))
        time.sleep(8+2*j)
    hashes={};stats=[]
    for c in AUTO:
        file=output/(c+'.ev')
        v=np.fromfile(file,dtype='<u8')
        assert len(v)>0 and len(v)*8==file.stat().st_size
        hashes[c]=hash_file(file)
        position=v>>32
        assert np.max(position)<LENGTHS[c]-1
        length=(v>>15)&1023
        assert np.all((length==0)|((length>=74)&(length<=1000)))
        cells=(v>>11)&15
        assert set(cells)==set(range(16))
        stats.append(dict(chrom=c,run=run,spots=COUNT,events=len(v),mate1=int(((v>>30)&1==0).sum()),
                         plus=int(((v>>31)&1==0).sum()),partner=int((length>0).sum()),bytes=file.stat().st_size,
                         sha256=hashes[c]))
    doc=dict(input=info,sha256=hashes,diagnostics=stats)
    tmp=check.with_suffix('.partial')
    tmp.write_text(json.dumps(doc,indent=2)+'\n')
    tmp.replace(check)
    print(run,'validated',len(stats),sum(t['events'] for t in stats),flush=True)
    return doc


def main():
    resource.setrlimit(resource.RLIMIT_CORE,(0,0))
    assert sys.byteorder=='little'
    p=argparse.ArgumentParser()
    p.add_argument('group',choices=['all','first'])
    args=p.parse_args()
    r=read(TAB/'gu_sequencing.tsv')
    assert len(r)==16 and r.run.is_unique
    tags={'WT':0,'3a1KO':1,'3a1dN':2,'3a2KO':3}
    r=r.assign(priority=r.genotype.map(tags)).sort_values(['rep','priority','material'],ascending=[True,True,False])
    if args.group=='first':r=r.iloc[:2]
    refs={str(f):hash_file(f) for f in [FA,INDEX,MAP,SOURCE/'full_map.cpp',SOURCE/'map40.cpp',Path(__file__)]}
    print(refs,flush=True)
    rows=[]
    for x in r.itertuples():
        report=one_sample(x,refs)
        rows+=report['diagnostics']
    write(pd.DataFrame(rows),TAB/f'strand_sources_{args.group}.tsv')


if __name__=='__main__':main()
