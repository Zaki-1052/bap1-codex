# investigations/local_rna/collect_tiles.py
"""Collect all fixed-grid window RNA profiles from original adult BAMs with a one-pass HTSlib program."""
import argparse
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import json
import subprocess
import shlex
from time import monotonic
import numpy as np
import pandas as pd
import pysam
from common import R,W,L,AUTO,LENGTHS,read,write,hash_file
from extract import filter_read,strand_of,local,cigar_junctions

HERE=Path(__file__).resolve().parent
RES=HERE/'results'
STORE=W/'retained/local_rna/tiles'
PANEL=R/'investigations/acquisition/results/windows.parquet'
RNA=R/'investigations/rna/tables'
BAM=L/'rnaseq/mouse/aligned'
PROGRAM=W/'retained/local_rna/tile_counts'
SOURCE=HERE/'tile_counts.cpp'
SEED=2218
NCOL=37


def initialize():
    STORE.mkdir(exist_ok=True)
    x=pd.read_parquet(PANEL)
    assert not x.duplicated(['chrom','start']).any()
    assert np.array_equal(x.center,x.start+250) and np.array_equal(x.end,x.start+500)
    assert x.chrom.isin(AUTO).all() and x.start.ge(2000).all()
    assert (x.center+2000<=x.chrom.map(LENGTHS)).all()
    panel=x[['chrom','start']].copy()
    panel.insert(0,'id',np.arange(len(x)))
    write(panel,STORE/'tile_sites.tsv')
    state=dict(panel=str(PANEL),panel_sha=hash_file(PANEL),n=len(x),
               site_set=str(STORE/'tile_sites.tsv'),site_set_sha=hash_file(STORE/'tile_sites.tsv'),
               program=hash_file(PROGRAM),source=hash_file(SOURCE))
    (RES/'tile_inputs.json').write_text(json.dumps(state,indent=2)+'\n')
    return panel,state


def multicount(row,panel,run):
    name=row.public_name
    bam=BAM/f'{name}_Aligned.sortedByCoord.out.bam'
    dest=STORE/(name+'.npz')
    audit=STORE/(name+'.json')
    tmp=STORE/(name+'.partial')
    state=dict(sample=name,accession=row.accession,bam=str(bam),size=bam.stat().st_size,
               mtime_ns=bam.stat().st_mtime_ns,**run)
    if audit.exists():
        saved=json.loads(audit.read_text())
        assert all(saved[k]==v for k,v in state.items())
        assert saved['result_sha']==hash_file(dest)
        return saved
    cmd=[str(PROGRAM),str(STORE/'tile_sites.tsv'),str(bam),str(tmp)]
    print('begin',name,shlex.join(cmd),flush=True)
    start=monotonic()
    done=subprocess.run(cmd,stdout=subprocess.PIPE,stderr=subprocess.PIPE,text=True)
    if done.returncode:
        print('error',name,done.returncode,done.stdout,done.stderr,flush=True)
        done.check_returncode()
    keys=['records','eligible','pairs','single','inconsistent','genomic_fragments','duplicate_flag','max_pending']
    state.update(dict(zip(keys,map(int,done.stderr.strip().split()),strict=True)))
    assert state['inconsistent']==0,state
    assert state['eligible']==2*state['pairs']+state['single']
    assert state['genomic_fragments']==state['pairs']+state['single']
    with pysam.AlignmentFile(bam,'rb') as h:
        assert state['records']==h.mapped+h.unmapped
        assert all(h.get_reference_length(c)==LENGTHS[c] for c in AUTO)
    data=np.fromfile(tmp,dtype='<i4')
    assert data.size==len(panel)*NCOL
    data=data.reshape(-1,NCOL)
    order=np.argsort(data[:,0])
    data=data[order]
    assert np.array_equal(data[:,0],panel.id) and (data>=0).all()
    n=data[:,1:3];j=data[:,3:5];b=data[:,5:].reshape(-1,2,16)
    assert np.array_equal(n>0,b[:,:,7:9].sum(axis=-1)>0)
    np.savez_compressed(dest,n=n,j=j,b=b)
    tmp.unlink()
    state['result_sha']=hash_file(dest)
    state['elapsed_sec']=round(monotonic()-start,1)
    partial=audit.with_suffix('.partial')
    partial.write_text(json.dumps(state,indent=2)+'\n')
    partial.replace(audit)
    print('complete',name,{k:state[k] for k in [*keys,'elapsed_sec']},flush=True)
    return state


def direct(h,c,start):
    """Independent indexed check of core fragment and local endpoint counts."""
    groups=[set(),set()];jgroups=[set(),set()]
    for r in h.fetch(c,start-1,start+500):
        if not filter_read(r):continue
        strand=0 if strand_of(r)=='+' else 1
        if any(a<start+500 and b>start for a,b in r.get_blocks()):
            groups[strand].add(r.query_name)
        if any(start<=p<start+500 for j in cigar_junctions(r) for p in j):
            jgroups[strand].add(r.query_name)
    return np.array([len(z) for z in groups]),np.array([len(z) for z in jgroups])


def verify(panel,sample):
    with np.load(STORE/(sample+'.npz')) as z: data={k:z[k] for k in z.files}
    # A deterministic random panel plus high alignment-count cases, including junctions.
    rng=np.random.default_rng(SEED)
    order=np.unique(np.r_[rng.choice(len(panel),size=150,replace=False),
        np.argsort(data['n'].sum(axis=1))[-25:],np.argsort(data['j'].sum(axis=1))[-25:]])
    bpath=BAM/f'{sample}_Aligned.sortedByCoord.out.bam'
    checks=[]
    with pysam.AlignmentFile(bpath,'rb') as h:
        for i in order:
            site=panel.iloc[i]
            n,j=direct(h,site.chrom,site.start)
            _,_,base,_,_=local(h,site.chrom,site.start+250)
            bp=base[:,12:28]
            rec=dict(sample=sample,id=i,chrom=site.chrom,start=site.start,
                     n_match=bool(np.array_equal(n,data['n'][i])),
                     j_match=bool(np.array_equal(j,data['j'][i])),
                     bp_match=bool(np.array_equal(bp,data['b'][i])),
                     counted_fragments=int(n.sum()),junction_fragments=int(j.sum()),aligned_bp=int(bp.sum()))
            checks.append(rec)
    z=pd.DataFrame(checks)
    write(z,RES/f'tile_check_{sample}.tsv')
    print('verify',sample,len(z),'core reads',z.counted_fragments.sum(),
          'junction reads',z.junction_fragments.sum(),'aligned bases',z.aligned_bp.sum(),flush=True)
    assert z[['n_match','j_match','bp_match']].all().all(),z[~z[['n_match','j_match','bp_match']].all(axis=1)]


def main(threads,sample):
    panel,state=initialize()
    meta=read(RNA/'public_rnaseq_biology.tsv')
    meta=meta[meta.stage.eq('adult')].sort_values('public_name')
    if sample:
        meta=meta[meta.public_name.eq(sample)]
        assert len(meta)==1
    with ThreadPoolExecutor(threads) as pool:
        records=list(pool.map(lambda row:multicount(row,panel,state),meta.itertuples()))
    if sample:
        verify(panel,sample)
    else:
        verify(panel,'RNAseqLateCtrl1')
        verify(panel,'RNAseqLateMut1')
        (RES/'tile_bam_inputs.json').write_text(json.dumps(records,indent=2)+'\n')
        rows=[]
        for d in records:
            rows.append({k:v for k,v in d.items() if k not in ('panel_sha','result_sha','program','source','site_set_sha')})
        write(pd.DataFrame(rows),RES/'tile_bam_qc.tsv')


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--threads',choices=[1,2],type=int,default=2)
    p.add_argument('--sample')
    a=p.parse_args()
    main(a.threads,a.sample)
