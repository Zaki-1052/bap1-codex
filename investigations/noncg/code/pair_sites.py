# investigations/noncg/code/pair_sites.py
"""Test each mutant versus each control at exactly the same covered CH positions."""
import os,sys,itertools,subprocess,argparse
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
import numpy as np
import pandas as pd
import h5py
from pilot_regions import WORK,OUT,CACHE,AUT,LABELS,CODES,sha256
from pilot_quantify import METHODS,SIDS,TRACKS,load

PAIRS=Path(os.environ['RAW'])/'matched'
COMPS=list(itertools.combinations(range(4),2))
TAGS=['CAC','CAA','CAG','CAT','CC','CTC','otherCT']
LOC=np.full(17,len(TAGS),dtype=np.uint8)
for code,word in zip(CODES,LABELS):
    tag='CC' if word.startswith('CC') else 'otherCT' if word.startswith('CT') and word!='CTC' else word
    LOC[code]=TAGS.index(tag)

def shared(a,b):
    # Align smaller ordered array to larger and recover entries shared by the pair.
    if len(a)>len(b):
        j,i=shared(b,a)
        return i,j
    j=np.minimum(b.searchsorted(a),len(b)-1)
    i=np.flatnonzero(a==b[j])
    return i,j[i]

def build(positions,ctx,delta,bnd,ix):
    idx=positions.searchsorted(bnd)
    assert idx[0]==0 and idx[-1]==len(positions)
    bins=np.repeat(np.arange(len(bnd)-1,dtype=np.int32),np.diff(idx))
    bins*=len(TAGS)+1
    bins+=ctx
    def integral(weight):
        counts=np.bincount(bins,weights=weight,minlength=(len(bnd)-1)*(len(TAGS)+1))
        raw=counts.reshape(-1,len(TAGS)+1)[:,:-1]
        pref=np.vstack((np.zeros((1,len(TAGS)),dtype=raw.dtype),raw.cumsum(axis=0)))
        return pref[ix[1]]-pref[ix[0]]
    n=integral(None)
    d=integral(delta)
    assert ((n>=0)&(np.abs(d)<=n+1e-7)).all()
    return n.astype(np.int32),d

def check(n,d,t,a,b,c,x,y,v,rng):
    # Drop the vectorized alignment. Reconstruct selected pairs as positions in two dictionaries.
    for k in rng.integers(0,len(t),size=12):
        left,right=int(t.start.iloc[k]),int(t.end.iloc[k])
        i,j=a.searchsorted([left,right])
        l,m=x.searchsorted([left,right])
        idx={key:(tag,val) for key,tag,val in zip(a[i:j],b[i:j],c[i:j])}
        counts=np.zeros(len(TAGS),int);diff=np.zeros(len(TAGS),float)
        for pos,tag,val in zip(x[l:m],y[l:m],v[l:m]):
            if pos not in idx or tag>=len(TAGS): continue
            tag2,old=idx[pos]
            assert tag2==tag
            counts[tag]+=1
            diff[tag]+=float(val)-float(old)
        np.testing.assert_array_equal(n[k],counts)
        np.testing.assert_allclose(d[k],diff,rtol=0,atol=1e-7)

def run(chrom):
    data=pd.read_csv(WORK/f'{chrom}.tsv',sep='\t')
    bnd=np.unique(np.r_[0,data.start,data.end,np.iinfo(np.int32).max]).astype(np.int32)
    ix=np.vstack([bnd.searchsorted(data.start),bnd.searchsorted(data.end)])
    rng=np.random.default_rng(1907+int(chrom[3:]))
    tmp=Path(os.environ['TMPDIR'])/f'paired_{chrom}.h5'
    with h5py.File(CACHE/f'{chrom}.h5','r') as h,h5py.File(tmp,'w') as out:
        out.attrs['script_sha']=sha256(Path(__file__))
        out.attrs['contexts']=TAGS
        out.attrs['comparisons']=[f'{i}{j}' for i,j in COMPS]+['all']
        out['row']=data.row.to_numpy()
        for method in METHODS:
            grp=out.create_group(method)
            mats=[]
            for sid in SIDS:
                g=h[method+'_'+sid]
                p,c,v=g['p'][:],LOC[g['c'][:]],g['v'][:]
                assert (np.diff(p)>0).all()
                mats.append((p,c,v))
            nlist=[];dlist=[]
            for i,j in COMPS:
                p1,c1,v1=mats[i]
                p2,c2,v2=mats[j]
                k,l=shared(p1,p2)
                assert (c1[k]==c2[l]).all()
                n,d=build(p1[k],c1[k],v2[l].astype('f8')-v1[k],bnd,ix)
                check(n,d,data,p1,c1,v1,p2,c2,v2,rng)
                nlist.append(n);dlist.append(d)
            # Common positions in all four, genotype difference with equal mouse weight.
            common=mats[0][0]
            for p,c,v in mats[1:]:
                k,l=shared(common,p)
                common=common[k]
            dx=np.zeros(len(common),dtype='f8')
            for index,(p,c,v) in enumerate(mats):
                j=p.searchsorted(common)
                assert (p[j]==common).all()
                dx+=(.5 if index>=2 else -.5)*v[j]
            n,d=build(common,c[j],dx,bnd,ix)
            nlist.append(n);dlist.append(d)
            for key,arr in [('n',np.stack(nlist,axis=1)),('d',np.stack(dlist,axis=1))]:
                grp.create_dataset(key,data=arr,compression='gzip',compression_opts=1,shuffle=True)
            print(chrom,method,'common positions',len(common),'direct comparisons',len(COMPS)*12,flush=True)
            del mats,k,l,p1,p2,c1,c2,v1,v2
    os.replace(tmp,PAIRS/f'{chrom}.h5')

def launch(chrom):
    subprocess.run([sys.executable,__file__,'--child',chrom],check=True)

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--workers',type=int,default=2)
    p.add_argument('--child',choices=AUT)
    args=p.parse_args()
    PAIRS.mkdir(exist_ok=True)
    if args.child:
        run(args.child)
    else:
        with ThreadPoolExecutor(args.workers) as pool:
            list(pool.map(launch,AUT))
