# investigations/polycomb/code/shipman_input.py
"""Verify the high/low residual profile against same-line input DNA from public reads."""
from checkpoint_me3 import BIN, INDEX, SOURCE as PARSER_SOURCE, PACK, DT, METRICS, log, cmdline
from helpers import *
import argparse, re, requests, json, hashlib, shutil, subprocess, io, pysam, sys
from concurrent.futures import ThreadPoolExecutor

STUDY=RET/'assay_controls'
DEST=SCRATCH/'quintuple'
DEST.mkdir(exist_ok=True)
GEO=RET/'specificity/GSE243566_gsm.txt'
SEED=774105
TARGET=1500000
def info():
    rows=[]
    for entry in GEO.read_text().split('^SAMPLE = ')[1:]:
        fields=entry.splitlines()
        gsm=fields[0];title=fields[1].split(' = ')[1]
        query=re.fullmatch('C3H10T1-2_NSD123_SETD2_ASH1L_QuiKO_(input|H3K36me3)_rep([123])',title)
        if query is None:continue
        assert 'genotype: NSD1/2/3 SETD2 ASH1L quintuple knock-out' in entry
        if query[1]=='input':assert 'chip antibody: none' in entry
        else:assert 'H3K36me3 (Active Motif, 61101)' in entry
        assert 'Assembly: mm10' in entry
        biosample=re.search(r'!Sample_relation = BioSample: .+/(SAMN\d+)',entry)[1]
        experiment=re.search(r'!Sample_relation = SRA: .+?term=(SRX\d+)',entry)[1]
        cols=['run_accession','experiment_accession','sample_accession','read_count','base_count','library_layout','library_strategy','library_source','fastq_ftp','fastq_md5','fastq_bytes']
        src='https://www.ebi.ac.uk/ena/portal/api/filereport'
        x=requests.get(src,params={'accession':experiment,'result':'read_run','format':'tsv','fields':','.join(cols)},timeout=(20,90))
        log(x.url,x.status_code)
        x.raise_for_status()
        y=pd.read_csv(io.StringIO(x.text),sep='\t')
        assert len(y)==1 and y.columns.to_list()==cols
        r=y.iloc[0]
        assert r.experiment_accession==experiment and r.sample_accession==biosample
        assert r.library_layout=='PAIRED' and r.library_source=='GENOMIC' and r.library_strategy=='ChIP-Seq'
        log(gsm,title,r.run_accession,r.read_count,r.base_count,r.fastq_bytes)
        urls=r.fastq_ftp.split(';')
        assert len(urls)==2 and r.read_count>TARGET
        data=dict(gsm=gsm,title=title,mark=query[1],rep=int(query[2]),metadata=x.url,experiment=experiment,
                  biosample=biosample,accession=r.run_accession,reads=r.read_count,bases=r.base_count)
        for i,(path,md5,n) in enumerate(zip(urls,r.fastq_md5.split(';'),r.fastq_bytes.split(';'),strict=True),1):
            assert path.startswith('ftp.sra.ebi.ac.uk/') and path.endswith(f'{r.run_accession}_{i}.fastq.gz')
            data.update({f'url{i}':'https://'+path,f'md5{i}':md5,f'size{i}':int(n)})
        rows.append(data)
    d=pd.DataFrame(rows).sort_values(['rep','mark'],ascending=[True,False])
    assert len(d)==6 and d.accession.is_unique
    write(d,TAB/'shipman_read_sources.tsv')

def download(r):
    if shutil.disk_usage(DEST).free < (62*1024**3 + int(r.size1)+int(r.size2)):
        raise RuntimeError('protect free space')
    def download_mate(j):
        path=DEST/f'{r.accession}_{j}.fastq.gz'
        n=int(getattr(r,f'size{j}'))
        md5=getattr(r,f'md5{j}')
        if not path.exists() or path.stat().st_size!=n:
            cmd=['curl','--fail','--location','--silent','--show-error','--connect-timeout','30','--retry','4',
                 '--max-time','7200','--continue-at','-','--output',path,getattr(r,f'url{j}')]
            for attempt in range(1,6):
                # A number of long ENA transfers finish with CURL_PARTIAL_FILE.
                # Retry only incomplete network transfers. Curl resumes at the last byte.
                status=subprocess.run(cmdline(cmd)).returncode
                if status==0:break
                observed=path.stat().st_size if path.exists() else 0
                log('curl failure',r.accession,j,status,'attempt',attempt,'bytes',observed)
                if status not in (18,28,56) or observed>=n or attempt==5:
                    raise subprocess.CalledProcessError(status,cmd)
        with path.open('rb') as f:
            check=hashlib.file_digest(f,'md5').hexdigest()
        log(path.name,path.stat().st_size,check)
        assert n==path.stat().st_size and md5==check
        return path
    # No concurrency across libraries. The two mate downloads have distinct paths and checksums.
    with ThreadPoolExecutor(max_workers=2) as pool:
        return list(pool.map(download_mate,[1,2]))

def prepare(r):
    target=STUDY/(r.accession+'_draw.json')
    names=[DEST/f'{r.accession}_selected_{j}.fastq' for j in [1,2]]
    if target.exists():
        record=json.loads(target.read_text())
        assert record['count']==TARGET and record['base_seed']==SEED
        assert [hash_file(f) for f in names]==record['files']
        return names
    src=download(r)
    rng=np.random.default_rng([SEED,int(r.accession[3:])])
    selected=np.zeros(r.reads,dtype=bool)
    selected[rng.choice(r.reads,TARGET,replace=False)]=True
    assert selected.sum()==TARGET
    count=0
    with pysam.FastxFile(str(src[0]),persist=False) as a, pysam.FastxFile(str(src[1]),persist=False) as b, names[0].open('w') as u,names[1].open('w') as v:
        for i,(x,y) in enumerate(zip(a,b,strict=True)):
            if not selected[i]:continue
            first=x.name.removesuffix('/1')
            assert first==y.name.removesuffix('/2')
            assert x.quality and y.quality and len(x.quality)==len(x.sequence) and len(y.quality)==len(y.sequence)
            # Preserve reads and qualities, discard only optional comments from the names.
            for mate,seq,out in [(1,x,u),(2,y,v)]:
                out.write(f'@{first}/{mate}\n{seq.sequence}\n+\n{seq.quality}\n')
            count+=1
    assert i+1==r.reads and count==TARGET
    rec=dict(accession=r.accession,n=r.reads,count=count,base_seed=SEED,numpy=np.__version__,pysam=pysam.__version__,
             mask_sha=hashlib.sha256(selected.tobytes()).hexdigest(),files=[hash_file(f) for f in names])
    log(rec)
    tmp=target.with_suffix('.partial')
    tmp.write_text(json.dumps(rec,indent=2));tmp.replace(target)
    for f in src:f.unlink()
    return names

def align(r):
    target=STUDY/(r.accession+'_pairs.json')
    destination=STUDY/(r.accession+'_pairs.bin')
    if target.exists():
        info=json.loads(target.read_text())
        assert info['sha']==hash_file(destination)
        return info
    tracks=prepare(r)
    # Matched low-depth check on mouse alignments. Direct CPM values from the public full-depth tracks remain distinct.
    assert hash_file(PARSER_SOURCE)=='5f1fa947f02b0f67c06aeedf402e30d8511ef181cb89c5c3cabb2b8d9deed9cc'
    assert sys.byteorder=='little'
    cmd=[BIN/'bowtie2','-p','1','--dovetail','--phred33','--seed','1','-x',INDEX,'-1',tracks[0],'-2',tracks[1]]
    log('reader',PACK,hash_file(PACK))
    p=subprocess.Popen(cmdline(cmd),stdout=subprocess.PIPE,cwd=DEST)
    try:
        result=subprocess.run(cmdline([PACK,'-',destination]),stdin=p.stdout,stdout=subprocess.PIPE,cwd=DEST)
    finally:
        p.stdout.close()
        status=p.wait()
    log('return',status,result.returncode)
    if status or result.returncode:raise RuntimeError((r.accession,status,result.returncode))
    counts=dict(zip(METRICS,map(int,result.stdout.split()),strict=True))
    assert counts['all_pairs']==TARGET and counts['autosomes']*DT.itemsize==destination.stat().st_size
    assert 0<counts['mapq30']<=counts['autosomes']<=counts['proper']<=TARGET
    pairs=np.fromfile(destination,DT)
    assert (pairs['mapq']>=30).sum()==counts['mapq30']
    assert np.all(pairs['span']>0)
    assert np.all((pairs['ch']>0)&(pairs['ch']<20))
    assert np.all(pairs['left']+pairs['span']<=np.array([0]+[LENGTHS[c] for c in AUTO])[pairs['ch']])
    out=dict(accession=r.accession,gsm=r.gsm,mark=r.mark,rep=r.rep,sha=hash_file(destination),**counts)
    log(out)
    tmp=target.with_suffix('.partial')
    tmp.write_text(json.dumps(out,indent=2));tmp.replace(target)
    for f in tracks:f.unlink()
    return out

def advance():
    d=read(TAB/'shipman_read_sources.tsv')
    rows=[]
    for r in d.itertuples(index=False):
        if not (STUDY/(r.accession+'_pairs.json')).exists():
            if not (STUDY/(r.accession+'_draw.json')).exists():
                prepare(r)
            else:align(r)
            return False
        rows.append(align(r))
    assert len(rows)==6
    write(pd.DataFrame(rows),TAB/'shipman_mappings.tsv')
    return True

if __name__=='__main__':
    a=argparse.ArgumentParser()
    a.add_argument('stage',choices=['metadata','step'])
    args=a.parse_args()
    if args.stage=='metadata':info()
    else:print('finished' if advance() else 'more',flush=True)
