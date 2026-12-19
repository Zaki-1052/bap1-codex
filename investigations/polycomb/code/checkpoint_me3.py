# investigations/polycomb/code/checkpoint_me3.py
"""Continue public_me3 with checked, restartable chunks following an interrupted shell.
The compiled reader from the fragments study implements the same pair definition.
"""
from public_me3 import *
import sys
from time import time

PACK=W/'retained/fragments/pairs'
SOURCE=R/'investigations/fragments/pairs.cpp'
DT=np.dtype(dict(names=['left','span','ch','mapq','fwd_r1'],formats=['<u4','<u2','u1','u1','u1'],offsets=[0,4,6,7,8],itemsize=12))
METRICS=['all_pairs','proper','autosomes','mapq30','sex_x','sex_y','disagree_tlen']
pa.set_cpu_count(1)
pa.set_io_thread_count(1)
def save(path,v):
    temp=path.with_suffix('.part')
    temp.write_text(json.dumps(v,indent=2))
    temp.replace(path)

def cmdline(args):
    cmd=list(map(str,args))
    log(shlex.join(cmd))
    return cmd

def prepare(r,folder):
    done=TAB/(r.accession+'_trimmed.json')
    if done.exists():
        info=json.loads(done.read_text())
        assert all(hash_file(folder/k)==v for k,v in info['files'].items())
        return info
    src=download(r)
    for f in folder.glob("*.trim[12].fq.gz"):
        f.unlink()
    cmd=[BIN/"fastp","-i",src[0],"-I",src[1],"-o",folder/'trim1.fq.gz',"-O",folder/'trim2.fq.gz',
         "--thread","2","--length_required","20","--detect_adapter_for_pe","--trim_poly_g","--compression","1",
         "--split_by_lines","12000000","--json",folder/'fastp.json',"--html",folder/'fastp.html']
    subprocess.run(cmdline(cmd),check=True,cwd=folder)
    raw=json.loads((folder/'fastp.json').read_text())
    qc=raw['summary']
    assert qc['before_filtering']['total_reads']==2*r.reads and qc['before_filtering']['total_bases']==r.bases
    assert qc['after_filtering']['total_reads']%2==0
    parts=sorted(f.name.split('.')[0] for f in folder.glob('*.trim1.fq.gz'))
    assert parts and parts==sorted(f.name.split('.')[0] for f in folder.glob('*.trim2.fq.gz'))
    hashes={f.name:hash_file(f) for f in sorted(folder.glob("*.trim[12].fq.gz"))}
    info=dict(parts=parts,summary=qc,files=hashes,filtering=raw["filtering_result"],duplication=raw["duplication"])
    save(done,info)
    for f in src:f.unlink()
    log(r.accession,'trim passed',len(parts),'chunks')
    return info

def chunk(folder,part):
    info=folder/(part+'.json')
    out=folder/(part+'.bin')
    if info.exists():
        record=json.loads(info.read_text())
        assert record['sha']==hash_file(out)
        log(part,'already completed')
        return record
    inputs=[folder/(part+f'.trim{j}.fq.gz') for j in (1,2)]
    with gzip.open(inputs[0],'rb') as x,gzip.open(inputs[1],'rb') as y:
        first=x.readline().split();second=y.readline().split()
        assert bool(first)==bool(second)
        if first:assert first[0].removesuffix(b'/1')==second[0].removesuffix(b'/2')
    if not first:
        counts=[0]*len(METRICS)
        out.write_bytes(b"")
    else:
        cmd=[BIN/"bowtie2","-p","3","--dovetail","--phred33","--seed","1","-x",INDEX,"-1",inputs[0],"-2",inputs[1]]
        p=subprocess.Popen(cmdline(cmd),stdout=subprocess.PIPE,cwd=folder)
        try:
            q=subprocess.run(cmdline([PACK,'-',out]),stdin=p.stdout,stdout=subprocess.PIPE,cwd=folder)
        finally:
            p.stdout.close()
            status=p.wait()
        log('part',part,'bowtie exit',status,'reader exit',q.returncode)
        if status or q.returncode:raise RuntimeError((folder,part,status,q.returncode))
        counts=list(map(int,q.stdout.split()))
    assert len(counts)==len(METRICS)
    z=dict(zip(METRICS,counts))
    assert out.stat().st_size==z['autosomes']*DT.itemsize
    z['sha']=hash_file(out)
    save(info,z)
    log(part,z)
    return z

def one_sample(r):
    folder=SCR/r.accession
    folder.mkdir(exist_ok=True)
    info=TAB/(r.accession+'_aligned.json')
    dest=WORK/(r.accession+'.parquet')
    if info.exists():
        prev=json.loads(info.read_text())
        assert prev['label']==r.label and prev['hash']==hash_file(dest)
        log(r.accession,'passed previous checksum')
        return prev
    os.environ['TMPDIR']=str(folder)
    data=prepare(r,folder)
    chunks=[chunk(folder,p) for p in data['parts']]
    counts={key:sum(z[key] for z in chunks) for key in METRICS}
    assert counts['all_pairs']*2==data['summary']['after_filtering']['total_reads']
    assert 0<counts['mapq30']<=counts['autosomes']<=counts['proper']<=counts['all_pairs']
    frag=np.concatenate([np.fromfile(folder/(p+'.bin'),DT) for p in data['parts']])
    assert len(frag)==counts['autosomes'] and (frag['mapq']>=30).sum()==counts['mapq30']
    assert (frag['ch']>0).all() and (frag['ch']<20).all()
    assert (frag['left']+frag['span']<=np.array([0]+[LENGTHS[c] for c in AUTO])[frag['ch']]).all()
    order=np.lexsort(tuple(frag[k] for k in ['fwd_r1','mapq','span','left','ch']))
    f=frag[order]
    pq.write_table(pa.table({k:f[k] for k in ['ch','left','span','mapq','fwd_r1']}),dest,compression='zstd',
                    use_dictionary=['ch','span','mapq','fwd_r1'])
    assert pq.ParquetFile(dest).metadata.num_rows==len(f)
    saved=dict(accession=r.accession,label=r.label,input_pairs=r.reads,hash=hash_file(dest),
              bytes=dest.stat().st_size,median_span=float(np.median(f['span'])),**counts)
    save(TAB/(r.accession+"_fastp.json"),data['summary'])
    save(TAB/(r.accession+"_chunks.json"),dict(zip(data['parts'],chunks)))
    save(info,saved)
    log('complete',saved)
    for path in list(folder.glob('*.trim[12].fq.gz'))+list(folder.glob('*.bin'))+[folder/'fastp.json',folder/'fastp.html']:
        path.unlink()
    log('removed only verified working products',r.accession)
    return saved

def main():
    WORK.mkdir(exist_ok=True,parents=True);SCR.mkdir(exist_ok=True,parents=True)
    assert sys.byteorder=='little'
    assert hash_file(SOURCE)=='5f1fa947f02b0f67c06aeedf402e30d8511ef181cb89c5c3cabb2b8d9deed9cc'
    log('reader',PACK,hash_file(PACK),SOURCE,hash_file(SOURCE))
    metadata()
    rec=[]
    for r in inputs().itertuples(index=False):
        if shutil.disk_usage(SCR).free<68*1024**3:raise RuntimeError('disk space')
        rec.append(one_sample(r))
    write(pd.DataFrame(rec),TAB/'raw_me3_summary.tsv')
if __name__=='__main__':main()
