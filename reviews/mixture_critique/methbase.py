# reviews/mixture_critique/methbase.py
"""Fetch and verify Methbase's public mm39 counts through the UCSC API.

The USC hub does not serve direct files to our HTTP client. Preserve
UCSC's original gzip responses for the full autosomes, in regular chunks.
No lab coordinates or measurements enter any request.
"""
import gzip
import hashlib
import json
import os
from pathlib import Path
import ssl
import time
from urllib.error import HTTPError
from urllib.request import Request,urlopen
from urllib.parse import urlencode

import certifi
import numpy as np
import pandas as pd

review=Path(os.environ['REVIEW'])
results=review/'results'
path=Path(os.environ['WORK'])/'retained/mixture_critique/ucsc'
catalog=Path(os.environ['RESEARCH'])/'investigations/nanopore/results/mm39.tsv'
prefix='https://api.genome.ucsc.edu/'
hub='http://smithlab.usc.edu/trackdata/methylation/hub.txt'
ctx=ssl.create_default_context(cafile=certifi.where())
labels={'P7':'SRX33154112','P21':'SRX33154114'}


def obtain(url):
    for attempt in range(4):
        try:
            req=Request(url,headers={'Accept-Encoding':'gzip'})
            with urlopen(req,context=ctx,timeout=160) as f:
                if f.status!=200:
                    raise ValueError(f'Partial HTTP response {f.status} for {url}')
                data=f.read(80_000_000)
                assert len(data)<80_000_000
                if f.headers.get('Content-Encoding')!='gzip':
                    data=gzip.compress(data,compresslevel=4,mtime=0)
                return data
        except (HTTPError, OSError) as e:
            print('Transient failure',url,attempt,repr(e),flush=True)
            if attempt>=3 or (isinstance(e,HTTPError) and e.code<500 and e.code!=429):raise
            time.sleep(max(20*(attempt+1),int(e.headers.get('Retry-After',0)) if isinstance(e,HTTPError) else 0))


def verify_metadata():
    runs=pd.read_csv(results/'laas_runs.tsv',sep='\t')
    assert set(runs.loc[runs.treatment=='bisulfite-only','experiment_accession'])==set(labels.values())
    url=prefix+'list/tracks?genome=mm39;hubUrl='+hub
    print(url)
    info=json.loads(gzip.decompress(obtain(url)))['mm39']['SRP696030']
    found=[]
    for tag,element in info.items():
        if type(element)!=dict:continue
        for name,record in element.items():
            if type(record)!=dict or not record['type'].startswith('bigWig'):continue
            study,exp,kind=name.split('_')
            if exp in labels.values():
                found.append(dict(track=name,kind=kind,experiment=exp,url=record['bigDataUrl'],
                                  label=record['longLabel']))
    assert len(found)==4
    metadata=pd.DataFrame(found).sort_values('track')
    metadata.to_csv(results/'methbase_tracks.tsv',sep='\t',index=False)
    print(metadata.to_string(index=False),flush=True)
    return metadata.set_index('track')


def inspect(data,chrom,size,lo,hi,met,cov,info):
    d=json.loads(gzip.decompress(data))
    assert d['genome']=='mm39' and d['hubUrl']==hub and d['trackType']=='bigWig'
    assert d['bigDataUrl']==info.at[cov,'url']
    assert d['chromSize']==size and d['start']==lo and d['end']==hi
    n=len(d[met])
    assert 2*n==d['itemsReturned']<1000000 and len(d[cov])==n and n>0
    for key in (met,cov):
        assert {r[0] for r in d[key]}=={chrom}
    x=np.array([r[1:] for r in d[met]],dtype=float)
    y=np.array([r[1:] for r in d[cov]],dtype=float)
    assert np.all(x[:,:2]==y[:,:2]) and np.all(np.diff(x[:,0])>0)
    assert x[0,0]>=lo and x[-1,1]<=hi and np.all(x[:,1]==x[:,0]+1)
    fraction=x[:,2]; depth=y[:,2]
    assert np.isfinite(fraction).all() and np.all((fraction>=0)&(fraction<=1))
    assert np.isfinite(depth).all() and np.all(depth>=0) and np.all(np.floor(depth)==depth)
    # The UCSC API rounds fractions to six significant digits. Test whether
    # a single integer numerator recovers each ratio with this precision.
    err=np.abs(depth*fraction-np.rint(depth*fraction))
    nonzero=depth>0
    return dict(records=n,covered=nonzero.sum(),integer_failures=(err>depth*5.6e-7+1e-7).sum(),
                coverage_min=depth.min(),coverage_max=depth.max(),mean_coverage=depth.mean(),
                mean_met=fraction[nonzero].mean(),largest_discrepancy=err.max(),
                bytes=len(data),sha256=hashlib.sha256(data).hexdigest())


def main():
    print('Versions',certifi.__version__,np.__version__,pd.__version__)
    path.mkdir(exist_ok=True)
    metadata=verify_metadata()
    lengths=pd.read_csv(catalog,sep='\t').set_index('chrom').length.to_dict()
    # Split at 24 Mb to keep both tracks combined below 1M returned items.
    # Avoid an almost empty terminal query by equalising chunk lengths.
    rows=[]
    for number in range(1,20):
        chrom=f'chr{number}'
        size=int(lengths[chrom])
        grid=np.linspace(0,size,int(np.ceil(size/24000000))+1,dtype='i8')
        for lo,hi in zip(grid,grid[1:]):
            for age,exp in labels.items():
                keys=[f'SRP696030_{exp}_{k}' for k in ['sym','coverage']]
                params=dict(hubUrl=hub,genome='mm39',track=','.join(keys),chrom=chrom,
                           start=lo,end=hi,jsonOutputArrays=1)
                url=prefix+'getData/track?'+urlencode(params,safe='/:,').replace('&',';')
                out=path/f'{exp}_{chrom}_{lo}_{hi}.json.gz'
                if out.exists(): data=out.read_bytes()
                else:
                    time.sleep(1)
                    data=obtain(url)
                rec=inspect(data,chrom,size,lo,hi,*keys,metadata)
                if not out.exists():
                    partial=out.with_suffix('.partial')
                    partial.write_bytes(data)
                    partial.rename(out)
                print(out.name,rec,flush=True)
                rows.append(dict(age=age,experiment=exp,chrom=chrom,lo=lo,hi=hi,
                                file=out.name,url=url,**rec))
    result=pd.DataFrame(rows)
    result.to_csv(results/'methbase_downloads.tsv',sep='\t',index=False)
    print(result.groupby('age')[['records','covered','integer_failures','bytes']].sum())


if __name__=='__main__':main()
