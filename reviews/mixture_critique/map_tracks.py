# reviews/mixture_critique/map_tracks.py
"""Map the independent BS-only processing to the existing exact conserved CpG grid."""
import argparse
import gzip
import hashlib
import json
import os
from pathlib import Path

import numpy as np
import pandas as pd

from measurements import ROOT,OUT,read,save,check

WORK=Path(os.environ['WORK'])
KEEP=WORK/'retained/mixture_critique'
MAPPED=KEEP/'mapped'
NANO=ROOT/'investigations/nanopore/results'
AGES=['P7','P21']
EXPERIMENTS=['SRX33154112','SRX33154114']


def ref_data(chrom):
    meta=read(NANO/'mm39.tsv').set_index('chrom').loc[chrom]
    path=WORK/'scratch/nanopore/reference'/f'{chrom}.npz'
    check(path,meta.sha256)
    with np.load(path) as f: genomic=f['cg']
    assert len(genomic)==meta.cg
    spec=read(NANO/'mapping.tsv').set_index('chrom').loc[chrom]
    path=WORK/'retained/nanopore/map'/f'{chrom}.npz'
    check(path,spec.sha256)
    with np.load(path) as f:
        pos10,pos39,steps=[f[k] for k in ['pos10','pos39','strand']]
    assert np.all((steps==0)==(pos39<0))
    valid=steps!=0
    i=np.searchsorted(genomic,pos39[valid])
    np.testing.assert_array_equal(genomic[i],pos39[valid])
    assert np.unique(i).size==len(i)
    return genomic,pos10,pos39,steps,i,int(meta.length)


def read_chunk(file,exp,chrom):
    with gzip.open(KEEP/'ucsc'/file,'rt') as f: d=json.load(f)
    met=d[f'SRP696030_{exp}_sym']
    cov=d[f'SRP696030_{exp}_coverage']
    assert d['genome']=='mm39' and len(met)==len(cov)==d['itemsReturned']//2
    assert all(a[0]==b[0]==chrom and a[1]==b[1] and a[2]==b[2]==a[1]+1 for a,b in zip(met,cov))
    pos=np.fromiter((x[1] for x in met),dtype='i4')
    freq=np.fromiter((x[3] for x in met),dtype='f8')
    dep=np.fromiter((x[3] for x in cov),dtype='f8')
    assert np.all(dep==np.floor(dep)) and np.max(dep)*5.6e-7<.5
    assert np.all((freq>=0)&(freq<=1))
    raw=freq*dep
    m=np.rint(raw)
    assert np.all(np.abs(raw-m)<=dep*5.6e-7+1e-7)
    return pos,m.astype('i4'),dep.astype('i4')


def chromosome(chrom,meta):
    genome,lab,other,strand,target,length=ref_data(chrom)
    records=[]; inputs={}
    counts=np.zeros((len(lab),2,2),dtype='i4')
    for j,(age,exp) in enumerate(zip(AGES,EXPERIMENTS)):
        if meta is None:
            files=sorted((KEEP/'ucsc').glob(f'{exp}_{chrom}_*.json.gz'),
                        key=lambda p:int(p.name.split('_')[2]))
        else:
            selected=meta[(meta.age==age)&(meta.chrom==chrom)].sort_values('lo')
            assert selected.experiment.eq(exp).all() and selected.integer_failures.eq(0).all()
            files=[KEEP/'ucsc'/f for f in selected.file]
            for row,path in zip(selected.itertuples(),files):check(path,row.sha256)
        start=0
        parts=[]
        for file in files:
            lo,hi=map(int,file.name.split('.')[0].split('_')[-2:])
            assert start==lo
            start=hi
            inputs[file.name]=hashlib.sha256(file.read_bytes()).hexdigest()
            parts.append(read_chunk(file.name,exp,chrom))
        assert start==length
        pos,modified,depth=[np.concatenate(z) for z in zip(*parts)]
        print(chrom,age,'expected reference and observed positions',len(genome),len(pos),
              'exact intersection',np.intersect1d(pos,genome).size,flush=True)
        # UCSC coverage includes unobserved reference CpGs as explicit zeros.
        np.testing.assert_array_equal(genome,pos)
        assert np.all((modified>=0)&(modified<=depth))
        counts[strand!=0,j,:]=np.column_stack([modified[target],depth[target]])
        records.append(dict(chrom=chrom,age=age,experiment=exp,autosomal_dyads=len(genome),
            nonzero=int((depth>0).sum()),all_calls=depth.sum(),modified=modified.sum(),
            n_lab=len(lab),n_mapped=len(target),n_inverted=int((strand<0).sum()),
            mapped_observed=int((depth[target]>0).sum()),mapped_five=int((depth[target]>=5).sum()),
            mapped_ten=int((depth[target]>=10).sum())))
    return dict(pos10=lab,pos39=other,strand=strand,counts=counts,ages=np.array(AGES)),records,inputs


def main():
    p=argparse.ArgumentParser()
    p.add_argument('--probe',help='Inspect one complete chromosome during retrieval')
    args=p.parse_args()
    if args.probe:
        _,rows,_=chromosome(args.probe,None)
        print(rows)
        return
    MAPPED.mkdir(exist_ok=True)
    meta=read(OUT/'methbase_downloads.tsv')
    assert meta.file.is_unique and len(meta.chrom.unique())==19
    table=[]; files=[]
    for n in range(1,20):
        chrom=f'chr{n}'
        path=MAPPED/f'{chrom}.npz'
        z,rows,inputs=chromosome(chrom,meta)
        table.extend(rows)
        partial=path.with_suffix('.partial.npz')
        np.savez_compressed(partial,**z)
        with np.load(partial) as f:
            for k,val in z.items():np.testing.assert_array_equal(f[k],val)
        sha=hashlib.sha256(partial.read_bytes()).hexdigest()
        if path.exists():check(path,sha)
        partial.replace(path)
        files.append(dict(chrom=chrom,file=str(path),bytes=path.stat().st_size,sha256=sha,source_files=len(inputs)))
    checks=save(table,'mapped_counts.tsv')
    save(files,'mapped_files.tsv')
    print(checks.groupby('age').sum(numeric_only=True).T.to_string())


if __name__=='__main__': main()
