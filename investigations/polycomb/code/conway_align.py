# investigations/polycomb/code/conway_align.py
"""Match the mouse and fly alignments by SRA spot ID for the independent ESC check."""
from conway_reads import *
from conway_reference import FLY
import re, pyarrow as pa, pyarrow.parquet as pq
pa.set_cpu_count(1)
pa.set_io_thread_count(1)
TOOL=SRC/'tools'
ALIGN=TOOL/'bowtie-align-s'
COMPACT=TOOL/'compact'
DT=np.dtype([('spot','<u4'),('left','<u4'),('span','<u2'),('ch','u1'),('forward','u1')])
assert DT.itemsize==12
MARKER=PRODUCTS/'aligned'
MARKER.mkdir(exist_ok=True)
REFS={'mouse':mouse_index(),'fly':FLY}

def command(sequence,species,offset,number,threads):
    return cmdline([ALIGN,'--chunkmbs','1024','-m','1','--best','-S','--no-unal','-q','-I','10','-X','1000',
         '-p',str(threads),'--seed','1','-s',str(offset),'-u',str(number),REFS[species],
         '-1',sequence[0],'-2',sequence[1]])

def statistics(logfile,mapped,excluded,n):
    # --no-unal suppresses failures, but in this release the -m excluded
    # pairs have two unmapped records. Require independent counts to agree.
    txt=logfile.read_text()
    print(txt,flush=True)
    def one_count(label):
        a=re.findall(label+r':\s+(\d+)',txt)
        if len(a)!=1:raise ValueError(('missing metric',label,txt[-800:]))
        return int(a[0])
    count=one_count('# reads processed')
    hits=one_count('# reads with at least one reported alignment')
    bad=one_count('# reads that failed to align')
    dropped=one_count('# reads with alignments suppressed due to -m')
    assert n==count and mapped==hits and dropped==excluded
    assert count==hits+bad+dropped
    return bad

def fragment_file(folder,species,offset):
    return folder/f'{species}_{offset}.bin'

def checks(x,record):
    assert len(x)==record['mapped']+record['suppressed']
    assert (x['ch']==0).sum()==record['suppressed']
    assert (x['span']>0).sum()==record['mapped']
    if record['species']=='fly':assert np.isin(x['ch'],[0,24]).all()
    else:assert x['ch'].max()<=23
    assert x['spot'].min()>0 and np.unique(x['spot']).size==len(x)

def align(inputs,folder,species,offset,number,threads):
    path=fragment_file(folder,species,offset)
    logpath=path.with_suffix('.txt')
    with logpath.open('w') as err:
        main=subprocess.Popen(command(inputs,species,offset,number,threads),stdout=subprocess.PIPE,cwd=folder,stderr=err)
        try:
            reader=subprocess.run(cmdline([COMPACT,species,'-',path]),stdin=main.stdout,stdout=subprocess.PIPE,cwd=folder)
        finally:
            main.stdout.close()
            status=main.wait()
    log('mapper status',status,'reader status',reader.returncode)
    if status or reader.returncode:
        print(logpath.read_text()[-2500:],flush=True)
        raise RuntimeError((status,reader.returncode))
    mapped,excluded,disagree=map(int,reader.stdout.split())
    failed=statistics(logpath,mapped,excluded,number)
    assert path.stat().st_size==(mapped+excluded)*DT.itemsize
    record=dict(species=species,offset=offset,number=number,threads=threads,mapped=mapped,suppressed=excluded,
                unaligned=failed,disagree_tlen=disagree,sha=hash_file(path))
    checks(np.fromfile(path,DT),record)
    save(path.with_suffix('.json'),record)
    log('verified',record)
    return record

def collect(info,folder,species,threads,portion):
    n=info['after_pairs']
    offset=0;paths=[];records=[]
    while offset<n:
        path=fragment_file(folder,species,offset)
        proof=path.with_suffix('.json')
        if proof.exists():
            note=json.loads(proof.read_text())
            assert path.exists() and note['offset']==offset and note['species']==species and 0<note['number']<=n-offset
        else:
            reads=[folder/'trim1.fq',folder/'trim2.fq']
            assert [hash_file(f) for f in reads]==info['trimmed']
            size=min(n-offset,portion*threads)
            align(reads,folder,species,offset,size,threads)
            return None
        records.append(note);paths.append(path)
        offset+=note['number']
    assert offset==n
    return records,paths

def reconcile(r,info,sources):
    # Reconcile all reported spots across the two separate references.
    raw={};total={};preserve=[]
    for species,(records,paths) in sources.items():
        assert sum(t['number'] for t in records)==info['after_pairs']
        for note,path in zip(records,paths,strict=True):
            assert note['sha']==hash_file(path)
            preserve.append(note)
        x=np.concatenate([np.fromfile(p,DT) for p in paths])
        y=x[np.argsort(x['spot'])]
        assert np.all(y['spot'][1:]>y['spot'][:-1])
        raw[species]=y
        for metric in ['mapped','suppressed','unaligned','disagree_tlen']:
            total[species+'_'+metric]=sum(t[metric] for t in records)
        assert (y['ch']>0).sum()==total[species+'_mapped']
    mouse=raw['mouse'];fly=raw['fly']
    both,i,j=np.intersect1d(mouse['spot'],fly['spot'],assume_unique=True,return_indices=True)
    assert np.array_equal(both,mouse['spot'][i]) and np.array_equal(both,fly['spot'][j])
    overlap=(mouse['ch'][i]>0)&(fly['ch'][j]>0)
    total['both_unique']=int(overlap.sum())
    total['both_any']=int(len(both))
    total['mouse_unique_fly_suppressed']=int(((mouse['ch'][i]>0)&(fly['ch'][j]==0)).sum())
    total['fly_unique_mouse_suppressed']=int(((fly['ch'][j]>0)&(mouse['ch'][i]==0)).sum())
    uu=mouse['ch']>0;uu[i]=False
    vv=fly['ch']>0;vv[j]=False
    assert int(uu.sum())==total['mouse_mapped']-total['both_unique']-total['mouse_unique_fly_suppressed']
    assert int(vv.sum())==total['fly_mapped']-total['both_unique']-total['fly_unique_mouse_suppressed']
    assert len(np.union1d(mouse['spot'],fly['spot']))<=info['after_pairs']
    a=mouse[uu];b=fly[vv]
    total['mouse_only']=int(len(a));total['fly_only']=int(len(b))
    total.update({k:int(np.sum(a['ch']==i)) for k,i in [('mouse_X',20),('mouse_Y',21),('mouse_mt',22),('mouse_other',23)]})
    def locate(ids):
        intervals=np.asarray(info['ranges'])
        group=np.searchsorted(intervals[:,2],ids)
        assert (ids>=intervals[group,1]).all()
        return intervals[group,0].astype('u1')
    assert (locate(mouse['spot'])<STRATA).all() and (locate(fly['spot'])<STRATA).all()
    use=a['ch']<=19
    mapped=a[use]
    total['autosomes']=int(len(mapped))
    assert len(mapped)>0
    assert (mapped['left']+mapped['span'] <= np.array([0]+[LENGTHS[c] for c in AUTO])[mapped['ch']]).all()
    order=np.lexsort(tuple(mapped[z] for z in ['spot','forward','span','left','ch']))
    hits=mapped[order]
    strata=locate(hits['spot'])
    duplicate=np.r_[False,(hits['ch'][1:]==hits['ch'][:-1])&(hits['left'][1:]==hits['left'][:-1])&(hits['span'][1:]==hits['span'][:-1])]
    total['unique_endpoints']=int((~duplicate).sum())
    total['median_span']=float(np.median(hits['span']))
    byblock={k:np.bincount(v,minlength=STRATA).tolist() for k,v in
             [('fly',locate(b['spot'])),('mouse',locate(a['spot'])),('auto',strata),('kept',strata[~duplicate])]}
    assert all(len(k)==STRATA for k in byblock.values())
    dest=MARKER/(r.run_accession+'.parquet')
    d={k:hits[k] for k in ['ch','left','span','forward']}
    d['stratum']=strata
    d['duplicate']=duplicate
    pq.write_table(pa.table(d),dest,compression='zstd',use_dictionary=['ch','span','forward','stratum'])
    assert pq.ParquetFile(dest).metadata.num_rows==len(hits)
    summary=dict(profile=PROFILE,reference_sha=hash_file(REFERENCE_FILE),gsm=r.gsm,run=r.run_accession,title=r.title,sample=r.sample_accession,
                input=r.input_gsm,source_md5=r.md5,selected=READS,used=info['after_pairs'],
                sha256=hash_file(dest),bytes=dest.stat().st_size,**total)
    save(READ_DATA/(r.run_accession+'_blocks.json'),dict(byblock=byblock,parts=preserve))
    save(READ_DATA/(r.run_accession+'_complete.json'),summary)
    log('verified',summary)
    folder=directory(r)
    for _,paths in sources.values():
        for path in paths:
            # Retain exact SRA spot IDs in the K36 pilot for paired cross-reference comparisons.
            if r.run_accession=='SRR14552224':
                out=PRODUCTS/'mapped_pilot'
                out.mkdir(exist_ok=True)
                shutil.copyfile(path,out/path.name)
                shutil.copyfile(path.with_suffix('.json'),out/path.with_suffix('.json').name)
                assert hash_file(path)==hash_file(out/path.name)
            path.unlink()
    for read in [folder/'trim1.fq',folder/'trim2.fq']:read.unlink()

def process(r,threads,portion):
    # Only compact alignment records are written here. Acquiring an archive
    # and selecting its mate pairs have stricter space checks in conway_reads.
    free=shutil.disk_usage(BASE_DIR).free
    log('ESC step free bytes',free)
    # With two million pairs, even two full 12-byte fragment streams and
    # a new Parquet fit well within 1 GiB. Never apply this to a new source.
    prepared=(READ_DATA/(r.run_accession+'_trim.json')).exists()
    limited=PROFILE=='full' and (TAB.parent/'logs/closeout_limits.tsv').is_file()
    floor=51 if limited and prepared else 55 if PROFILE=='full' else 60
    if free<=floor*1024**3:raise RuntimeError('protect disk')
    if not (READ_DATA/(r.run_accession+'_trim.json')).exists():
        if not (directory(r)/'source.json').exists():archive(r)
        else:trim(r)
        return
    info=json.loads((READ_DATA/(r.run_accession+'_trim.json')).read_text())
    assert info['md5']==r.md5 and info['ranges']==ranges(r)
    sources={}
    for name in ['fly','mouse']:
        part=collect(info,directory(r),name,threads,portion)
        if part is None:return
        sources[name]=part
    reconcile(r,info,sources)

def verified():
    p=read(REFERENCE_FILE)
    for k in ['mouse','fly']:
        files=p[p.organism.eq(k)]
        assert len(files)==6
        for f in files.itertuples(index=False):
            path=REFS[k].parent/Path(f.path).name
            assert path.stat().st_size==f.bytes
    log('software',ALIGN,hash_file(ALIGN),COMPACT,hash_file(COMPACT))
    meta=[]
    for r in SAMPLES.itertuples(index=False):
        proof=READ_DATA/(r.run_accession+'_complete.json')
        if not proof.exists():return r,False
        x=json.loads(proof.read_text())
        path=MARKER/(r.run_accession+'.parquet')
        if PROFILE=='full':
            assert x['profile']==PROFILE and x['reference_sha']==hash_file(REFERENCE_FILE)
        assert x['gsm']==r.gsm and x['source_md5']==r.md5 and x['bytes']==path.stat().st_size
        meta.append(x)
    for x in meta:assert x['sha256']==hash_file(MARKER/(x['run']+'.parquet'))
    write(pd.DataFrame(meta),TAB/'conway_complete.tsv')
    return None,True

def run(threads,portion):
    assert 1<=threads<=(7 if PROFILE=='full' else 4) and 100000<=portion<=2000000
    r,complete=verified()
    if complete:return True
    if PROFILE=='hard' and r.step>=2:
        raise ValueError('The hard-masked pilot was limited to the first two libraries')
    log('next',PROFILE,r.step,r.run_accession,r.title)
    process(r,threads,portion)
    return False
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--threads',type=int,required=True)
    p.add_argument('--portion',type=int,required=True)
    a=p.parse_args()
    print('finished' if run(a.threads,a.portion) else 'more',flush=True)
