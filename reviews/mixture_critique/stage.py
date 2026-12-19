# reviews/mixture_critique/stage.py
"""Stage completed chromosomes during UCSC retrieval. Verify all inputs before use."""
import argparse
import hashlib
import json
from pathlib import Path

import numpy as np
import pandas as pd

from map_tracks import AGES,MAPPED,KEEP,chromosome,OUT,read,save,check


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def stage(chrom):
    destination=MAPPED/f'{chrom}.npz'
    state=MAPPED/f'{chrom}.json'
    code=sha(Path('map_tracks.py'))
    if state.exists():
        meta=json.loads(state.read_text())
        assert meta['code']==code and meta['product']['sha256']==sha(destination)
        print('Previously completed',chrom)
        return
    z,rows,source=chromosome(chrom,None)
    temp=destination.with_suffix('.partial.npz')
    np.savez_compressed(temp,**z)
    with np.load(temp) as f:
        for k,v in z.items(): np.testing.assert_array_equal(f[k],v)
    if destination.exists():check(destination,sha(temp))
    temp.replace(destination)
    product=dict(chrom=chrom,file=str(destination),source_files=len(source),bytes=destination.stat().st_size,sha256=sha(destination))
    content=dict(code=code,product=product,source=source,rows=rows)
    tmp=state.with_suffix('.partial')
    tmp.write_text(json.dumps(content,indent=2,default=int))
    tmp.replace(state)
    print(product,flush=True)


def collect():
    metadata=read(OUT/'methbase_downloads.tsv')
    assert metadata.file.is_unique and metadata.integer_failures.eq(0).all() and metadata.chrom.nunique()==19
    sources=dict(zip(metadata.file,metadata.sha256))
    collected={}
    records=[];products=[]
    for n in range(1,20):
        chrom=f'chr{n}'
        info=json.loads((MAPPED/f'{chrom}.json').read_text())
        assert info['code']==sha(Path('map_tracks.py'))
        assert info['product']['chrom']==chrom
        assert set(info['source'])==set(metadata[metadata.chrom==chrom].file)
        for name,h in info['source'].items():
            check(KEEP/'ucsc'/name,h)
        collected.update(info['source'])
        records.extend(info['rows'])
        path=MAPPED/f'{chrom}.npz'
        check(path,info['product']['sha256'])
        with np.load(path) as f:
            assert f['ages'].tolist()==AGES
            z=f['counts']
            assert np.all((z[:,:,0]>=0)&(z[:,:,0]<=z[:,:,1]))
            for k in range(2):
                assert info['rows'][k]['mapped_five']==int((z[:,k,1]>=5).sum())
        products.append(info['product'])
    assert collected==sources
    checks=save(records,'mapped_counts.tsv')
    save(products,'mapped_files.tsv')
    print(checks.groupby('age').sum(numeric_only=True).T.to_string())


if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('--through',type=int,default=19)
    parser.add_argument('--collect',action='store_true')
    args=parser.parse_args()
    print('map_tracks.py',sha(Path('map_tracks.py')))
    MAPPED.mkdir(exist_ok=True)
    for i in range(1,args.through+1):stage(f'chr{i}')
    if args.collect:
        assert args.through==19
        collect()
