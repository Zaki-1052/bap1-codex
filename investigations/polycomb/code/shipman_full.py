# investigations/polycomb/code/shipman_full.py
"""Repeat the external depleted-antigen IP/input control using identical reads on the full reference."""
import hashlib
import json
import shutil
import subprocess
from pathlib import Path

import numpy as np
import pandas as pd

from checkpoint_me3 import BIN, PACK, SOURCE, DT, METRICS, log, cmdline, save
from helpers import LENGTHS, AUTO, RET, SCRATCH, TAB, hash_file, read, write
from mask_compare import verify_indices
from shipman_archive import get, tool, route, WORKING, STUDY, SEED, TARGET

FULL=STUDY/'full'
CACHE=SCRATCH/'depletion'
FULL.mkdir(exist_ok=True)
CACHE.mkdir(exist_ok=True)
BATCH=8000000
# First two libraries and previously verified offsets used 375,000 pairs.
# Continue from the actual prior end, with smaller subsequent checkpoints.
PORTION=125000
PRIOR_PORTION=375000


def selection(r):
    initial=json.loads((STUDY/(r.accession+'_draw.json')).read_text())
    rng=np.random.default_rng([SEED,int(r.accession[3:])])
    keep=np.zeros(r.reads,dtype=bool)
    keep[rng.choice(r.reads,TARGET,replace=False)]=True
    assert initial['mask_sha']==hashlib.sha256(keep.tobytes()).hexdigest()
    assert initial['n']==r.reads and initial['count']==TARGET
    return keep,initial


def read_part(r,folder,path,keep,start,end):
    cmd,env=tool(path,'--rows',f'{start+1}-{end}','--format','fastq1')
    paths=[folder/f'part_{start}_{m}.fq' for m in [1,2]]
    count=bases=0
    prefix=('@'+path.name+'.').encode()
    with subprocess.Popen(cmd,env=env,cwd=WORKING,stdout=subprocess.PIPE,bufsize=4*1024**2) as proc:
        buf=proc.stdout
        with paths[0].open('wb') as left,paths[1].open('wb') as right:
            for i,use in enumerate(keep[start:end],start+1):
                for j,handle in [(1,left),(2,right)]:
                    head=buf.readline()
                    seq=buf.readline()
                    sep=buf.readline()
                    quality=buf.readline()
                    assert len(seq)==len(quality)>1 and sep[0]==43 and head[0]==64
                    bases+=len(seq)-1
                    if use:
                        assert head.split(b' ',1)[0]==prefix+f'{i}.{j}'.encode()
                        handle.write(f'@{r.accession}.{i}/{j}\n'.encode()+seq+b'+\n'+quality)
                count+=int(use)
            assert not buf.readline()
        status=proc.wait()
    assert status==0 and count==int(keep[start:end].sum())
    info=dict(first=start+1,last=end,total=bases,pairs=count,sha=[hash_file(f) for f in paths])
    save(folder/f'part_{start}.json',info)
    log('verified section',r.accession,info)


def prepare(r,folder):
    path=WORKING/(r.accession+'.sra')
    uri,n,md5=route(r)
    check=folder/'source.json'
    if not check.is_file():
        assert get(r)==path
        save(check,dict(uri=uri,bytes=n,md5=md5,stamp=path.stat().st_mtime_ns))
        return
    assert json.loads(check.read_text())==dict(uri=uri,bytes=n,md5=md5,stamp=path.stat().st_mtime_ns)
    keep,original=selection(r)
    parts=[];total=count=0
    for start in range(0,r.reads,BATCH):
        end=min(r.reads,start+BATCH)
        note=folder/f'part_{start}.json'
        if not note.is_file():
            read_part(r,folder,path,keep,start,end)
            return
        meta=json.loads(note.read_text())
        assert meta['first']==start+1 and meta['last']==end
        total+=meta['total'];count+=meta['pairs']
        parts.append((start,meta))
    assert total==r.bases and count==TARGET
    outputs=[];remove=[]
    for j in [1,2]:
        target=folder/f'mate{j}.fq'
        with target.open('wb') as stream:
            for start,meta in parts:
                q=folder/f'part_{start}_{j}.fq'
                assert hash_file(q)==meta['sha'][j-1]
                with q.open('rb') as piece:
                    shutil.copyfileobj(piece,stream)
                remove.append(q)
        outputs.append(hash_file(target))
    assert outputs==original['files']
    save(FULL/(r.accession+'_draw.json'),dict(run=r.accession,files=outputs,mask_sha=original['mask_sha'],
                uri=uri,md5=md5,total=total,pairs=TARGET,numpy=np.__version__))
    log('MATCH with both original FASTQ files',r.accession,outputs)
    for p in [path,*remove]:
        p.unlink()


def align(r,folder,offset,n,full):
    assert hash_file(SOURCE)=='5f1fa947f02b0f67c06aeedf402e30d8511ef181cb89c5c3cabb2b8d9deed9cc'
    inputs=[folder/f'mate{i}.fq' for i in [1,2]]
    prior=json.loads((FULL/(r.accession+'_draw.json')).read_text())
    assert prior['files']==[hash_file(f) for f in inputs]
    cmd=[BIN/'bowtie2','-p','1','--dovetail','--phred33','--seed','1','-s',offset,'-u',n,
         '-x',full,'-1',inputs[0],'-2',inputs[1]]
    product=folder/f'{offset}.bin'
    p=subprocess.Popen(cmdline(cmd),stdout=subprocess.PIPE,cwd=folder)
    try:
        record=subprocess.run(cmdline([PACK,'-',product]),stdin=p.stdout,stdout=subprocess.PIPE,cwd=folder)
    finally:
        p.stdout.close()
        status=p.wait()
    if status or record.returncode:
        raise RuntimeError(('mapper',status,'reader',record.returncode))
    stats=dict(zip(METRICS,map(int,record.stdout.split()),strict=True))
    assert stats['all_pairs']==n and 0<stats['mapq30']<=stats['autosomes']<=stats['proper']<=n
    piece=np.fromfile(product,DT)
    assert len(piece)==stats['autosomes'] and int((piece['mapq']>=30).sum())==stats['mapq30']
    proof=dict(offset=offset,file=product.name,sha=hash_file(product),reference=str(full),reader=hash_file(PACK),**stats)
    save(product.with_suffix('.json'),proof)
    log('verified alignments',proof)


def aligned(r,folder,full):
    parts=[];status={k:0 for k in METRICS}
    offset=0
    while offset<TARGET:
        q=folder/f'{offset}.json'
        if not q.is_file():
            align(r,folder,offset,min(TARGET-offset,PORTION),full)
            return
        data=json.loads(q.read_text())
        n=data['all_pairs']
        assert n in [PORTION,PRIOR_PORTION] and 0<n<=TARGET-offset
        assert data['offset']==offset and data['reference']==str(full)
        assert data['reader']==hash_file(PACK) and data['file']==f'{offset}.bin'
        p=folder/data['file']
        assert hash_file(p)==data['sha'] and p.stat().st_size==data['autosomes']*DT.itemsize
        for key in METRICS:
            status[key]+=data[key]
        parts.append(p)
        offset+=n
    assert offset==TARGET and status['all_pairs']==TARGET
    q=FULL/(r.accession+'_pairs.bin')
    with q.open('wb') as h:
        for p in parts:
            with p.open('rb') as stream:
                shutil.copyfileobj(stream,h)
    a=np.fromfile(q,DT)
    assert len(a)==status['autosomes'] and status['all_pairs']==TARGET
    assert (a['span']>0).all() and (a['ch']>0).all() and (a['ch']<=19).all()
    assert np.all(a['left']+a['span']<=np.array([0]+[LENGTHS[c] for c in AUTO])[a['ch']])
    proof=dict(accession=r.accession,gsm=r.gsm,mark=r.mark,rep=r.rep,sha=hash_file(q),**status)
    save(FULL/(r.accession+'_pairs.json'),proof)
    log('verified full reference',proof)
    for p in [*parts,folder/'mate1.fq',folder/'mate2.fq']:
        p.unlink()


def advance():
    full=verify_indices()['full']
    manifest=read(TAB/'shipman_read_sources.tsv')
    assert len(manifest)==6 and manifest.accession.is_unique
    rows=[]
    for r in manifest.itertuples(index=False):
        done=FULL/(r.accession+'_pairs.json')
        if done.is_file():
            qc=json.loads(done.read_text())
            assert hash_file(FULL/(r.accession+'_pairs.bin'))==qc['sha']
            rows.append(qc)
            continue
        folder=CACHE/r.accession
        folder.mkdir(exist_ok=True)
        if shutil.disk_usage(folder).free<57*1024**3:
            raise RuntimeError('protect workspace')
        log('next',r.accession)
        if (FULL/(r.accession+'_draw.json')).is_file():
            aligned(r,folder,full)
        else:
            prepare(r,folder)
        return False
    write(pd.DataFrame(rows),TAB/'shipman_full_mappings.tsv')
    return True


if __name__=='__main__':
    print('finished' if advance() else 'more',flush=True)
