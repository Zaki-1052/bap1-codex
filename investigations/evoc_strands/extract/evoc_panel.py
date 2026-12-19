#!/usr/bin/env python3
# investigations/evoc_strands/extract/evoc_panel.py
"""Read selected CpG strand counts from two existing 6-base CG stores.

Requires numpy and zarr 2.x, as in the laboratory modality environment.
No input is altered, and only the selected 211,420 sites are written.
"""
import argparse
import csv
import gzip
import hashlib
import json
import os
from pathlib import Path
import sys
import time
from zipfile import ZipFile, ZIP_DEFLATED

import numpy as np
import zarr

HERE=Path(__file__).resolve().parent
FIELDS=['num_mc','num_hmc','num_modc','num_c','num_total']
TAGS=['adult','P12']


def require(value,reason):
    if not value:raise ValueError(reason)


def sha(path):
    with path.open('rb') as f:
        h=hashlib.sha256()
        for block in iter(lambda:f.read(1024*1024),b''):h.update(block)
        return h.hexdigest()


def decode_panel():
    spec=json.loads((HERE/'spec.json').read_text())
    source=HERE/'sites.tsv.gz'
    require(spec['panel']==sha(source) and spec['fields']==FIELDS,'Panel changed')
    require([v['stage'] for v in spec['datasets']]==TAGS,'Stage mismatch')
    data={}
    with gzip.open(source,'rt') as f:
        for j,row in enumerate(csv.DictReader(f,delimiter='\t')):
            c=row['chrom']
            require(c in {'chr'+str(i) for i in range(1,20)},'Unknown chromosome '+c)
            data.setdefault(c,[]).append((int(row['base'])-1,j))
    require(spec['targets']==sum(len(t) for t in data.values())==211420,'Target count')
    query={}
    for c,r in data.items():
        v=np.asarray(r,dtype='i8')
        require((np.diff(v[:,0])>=2).all(),'Overlapping targets on '+c)
        query[c]=v
    return spec,query


def describe(a):
    names=['contig','strand','ref_position','sample_id',*FIELDS]
    for name in names:require(name in a,'Required array absent: '+name)
    n=int(a['ref_position'].shape[0])
    ids=list(map(str,a['sample_id'][:]))
    require(len(ids)==len(set(ids)) and len(ids)>0,'Invalid sample names')
    require(a.attrs.get('context')=='CG','Expected a CG store')
    basis=int(a.attrs['coordinate_basis'])
    require(basis in [0,1],'Unknown coordinate basis')
    for k in ['contig','strand','ref_position']:require(a[k].shape==(n,),k+' shape')
    for k in FIELDS:
        require(a[k].shape==(n,len(ids)) and a[k].dtype.kind in 'ui',k+' count format')
    for k in ['strand','contig','sample_id']:
        require(a[k].dtype.kind in 'US','Expected text at '+k)
    return dict(n=n,samples=ids,basis=basis,context=a.attrs['context'],
         reference=a.attrs.get('ref_name'),chunks=list(map(int,a['num_modc'].chunks)),dtype=str(a['num_modc'].dtype))


def open_source(path,info):
    require(path.is_file(),'Missing '+str(path))
    with zarr.ZipStore(str(path),mode='r') as store:
        a=zarr.open_group(store=store,mode='r')['arrays']
        detail=describe(a)
        require(sorted(detail['samples'])==sorted(info['samples']),'Unexpected sample IDs in '+path.name)
        print(info['stage'],path,path.stat().st_size,'bytes',detail,flush=True)
    return detail


def select(a,query,order,detail,block=None):
    # Query keys are zero-based forward C positions. The counter for each
    # strand is kept separately even when both counts happen to be zero.
    n=detail['n']
    total=sum(len(z) for z in query.values())
    step=block or min(max(detail['chunks'][0],4096),500000)
    counters=np.zeros((2*total,len(order),len(FIELDS)),dtype='<u4')
    seen=np.zeros(2*total,dtype=bool)
    names={c:c for c in query}
    names.update({c[3:]:c for c in query if c.startswith('chr')})
    positions=a['ref_position']
    contigs=a['contig']
    strand=a['strand']
    data=[a[k] for k in FIELDS]
    for start in range(0,n,step):
        end=min(n,start+step)
        contig=contigs[start:end].astype('U',copy=False)
        index=positions[start:end].astype('i8')-detail['basis']
        side=strand[start:end].astype('U',copy=False)
        edges=np.r_[0,np.flatnonzero(contig[1:]!=contig[:-1])+1,len(index)]
        take=[];place=[]
        for l,r in zip(edges[:-1],edges[1:]):
            c=names.get(contig[l])
            if c is None:continue
            target=query[c]
            require(np.all((side[l:r]=='+')|(side[l:r]=='-')),'Missing DNA strands on '+c)
            reverse=(side[l:r]=='-').astype('i8')
            p=index[l:r]-reverse
            j=np.minimum(np.searchsorted(target[:,0],p),len(target)-1)
            hit=np.flatnonzero(target[j,0]==p)
            take.append(hit+l)
            place.append(2*target[j[hit],1]+reverse[hit])
        if not take:continue
        rows,slots=np.concatenate(take),np.concatenate(place)
        if len(rows)==0:continue
        require(not seen[slots].any() and len(np.unique(slots))==len(slots),'Duplicated CpG strand')
        for col,array in enumerate(data):
            x=array[start:end,:][rows][:,order]
            require(int(x.min())>=0 and int(x.max())<2**32,'Out-of-range count')
            counters[slots,:,col]=x
        seen[slots]=True
        if start%(step*50)==0:print('Read',end,'of',n,'rows, matched',int(seen.sum()),flush=True)
    require(seen.all(),'Missing '+str((~seen).sum())+' target strand positions')
    z=counters.reshape(total,2,len(order),len(FIELDS))
    m,h,b,u,t=[z[:,:,:,j].astype('u8') for j in range(5)]
    require((m+h<=b).all() and (b+u<=t).all(),'Invalid modification counts')
    return z


def scan(path,info,detail,query,out):
    tick=time.monotonic()
    initial=path.stat()
    with zarr.ZipStore(str(path),mode='r') as store:
        a=zarr.open_group(store=store,mode='r')['arrays']
        require(detail==describe(a),'Source headers changed')
        order=[detail['samples'].index(s) for s in info['samples']]
        y=select(a,query,order,detail)
    require((initial.st_size,initial.st_mtime_ns)==(path.stat().st_size,path.stat().st_mtime_ns),'Source changed')
    records=[]
    for j,sample in enumerate(info['samples']):
        x=y[:,:,j,:]
        collapsed=x.sum(axis=1,dtype='u8')
        require(int(collapsed.max())<2**32,'Out-of-range merged count')
        digest=hashlib.sha256(collapsed.astype('<u4').tobytes()).hexdigest()
        dtype='<u2' if int(x.max())<65536 else '<u4'
        raw=x.astype(dtype).tobytes()
        covered=(x[:,:,2].astype('u8')+x[:,:,3])>0
        rec=dict(sample=sample,max_count=int(x.max()),paired=int(covered.all(1).sum()),dtype=dtype,
              sha256=hashlib.sha256(raw).hexdigest(),merged_sha256=digest,match=digest==info['expected'][j])
        records.append(rec)
        out.writestr(sample+'.bin',raw)
        print(sample,rec['paired'],'paired, merged matches export',rec['match'],flush=True)
    print(info['stage'],'seconds',round(time.monotonic()-tick,1),flush=True)
    return dict(stage=info['stage'],source=str(path),source_bytes=initial.st_size,
       source_mtime_ns=initial.st_mtime_ns,header=detail,records=records)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--list',action='store_true',help='Check both paths, array layout and sample names only.')
    p.add_argument('--adult',type=Path,help='Override adult genome CG .zarrz path.')
    p.add_argument('--early',type=Path,help='Override P12 genome CG .zarrz path.')
    p.add_argument('--stage',choices=['both',*TAGS],default='both')
    p.add_argument('--out',type=Path,default=Path('evoc_strands.zip'))
    args=p.parse_args()
    print('Python',sys.version.split()[0],'NumPy',np.__version__,'Zarr',zarr.__version__,flush=True)
    require(zarr.__version__.split('.')[0]=='2','Use the laboratory modality environment with Zarr 2.x')
    spec,query=decode_panel()
    jobs=[]
    for item in spec['datasets']:
        stage=item['stage']
        if args.stage not in ['both',stage]:continue
        path=(args.adult if stage=='adult' else args.early) or Path(item['file'])
        header=open_source(path,item)
        jobs.append((path,item,header))
    if args.list:return
    dest=args.out
    tmp=Path(str(dest)+'.part')
    require(not dest.exists() and not tmp.exists(),'Choose a fresh --out name')
    report=dict(panel=spec['panel'],fields=FIELDS,targets=spec['targets'],script=sha(Path(__file__)),
           layout='site, strand (+ then -), field, C order',zarr=zarr.__version__,numpy=np.__version__,datasets=[])
    with ZipFile(tmp,'x',compression=ZIP_DEFLATED,compresslevel=4) as archive:
        for path,item,header in jobs:report['datasets'].append(scan(path,item,header,query,archive))
        archive.writestr('manifest.json',json.dumps(report,indent=2)+'\n')
    with ZipFile(tmp) as archive:require(archive.testzip() is None,'Archive failed checksum')
    os.link(tmp,dest)
    tmp.unlink()
    print('Saved',dest,dest.stat().st_size,'bytes',sha(dest),flush=True)
    require(all(r['match'] for d in report['datasets'] for r in d['records']),
            'Saved the archive. Some merged counts differ from the earlier export. Please preserve this result for review.')


if __name__=='__main__':main()
