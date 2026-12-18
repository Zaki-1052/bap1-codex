# investigations/contacts/code/contact_data.py
"""Extract observed/expected promoter contacts and paired background bins."""
from common import *
from raw_maps import RAWDIR, map_path, cool_path, DMAX
from scipy.stats import spearmanr
from scipy.ndimage import minimum_filter1d
import h5py
import argparse

OFFSETS=np.arange(-200,201,dtype=np.int32)
PAIR=np.abs(OFFSETS)>=4
STUDY=CACHE/'promoter_contacts'
STUDY.mkdir(exist_ok=True)

def path_oe(age,method,width):
    return STUDY/f'{age}_{method}_{width}.npy'

def load_oe(age,method,width):
    return np.load(path_oe(age,method,width),mmap_mode='r')

def covariates(age,method,bins):
    ancillary=bins[['chrom','start','clean']].copy()
    qc=[]
    for s in SAMPLES:
        d=pd.read_parquet(RAWDIR/f'{age}_{s}_coverage.parquet')
        d['depth']=d.mid+d.far
        if method=='ice':
            vals=np.load(RAWDIR/f'{age}_{s}_ice.npy')
            with h5py.File(cool_path(age,s),'r') as c:
                names=c['chroms/name'].asstr()[:]
                starts=c['bins/start'][:]
                chrs=names[c['bins/chrom'][:]]
                assert vals.shape==starts.shape
                auto=np.isin(chrs,AUTOS)
                assert np.array_equal(starts[auto],d.start.to_numpy())
                assert np.array_equal(chrs[auto],d.chrom.to_numpy())
                d['hictk']=vals[auto]
        median=d.groupby('chrom').depth.transform('median')
        assert median.min()>0
        d['scaled']=d.depth/median
        if method=='vc':
            d['weight']=1/d.scaled
        elif method=='raw':
            d['weight']=1.
        elif method=='ice':
            # Native hictk stdout weights here are checked against true cis marginals
            # in check_ice.py. Require the measured sign before using them.
            z=(d.hictk>0)&np.isfinite(d.hictk)&d.scaled.between(.2,4.)
            rho=spearmanr(d.loc[z,'hictk'],d.loc[z,'scaled']).statistic
            print(age,s,'native ICE rank correlation with coverage',rho)
            assert rho < -.8, 'Expected multiplicative weights in hictk --stdout output'
            d['weight']=d.hictk
        else: raise ValueError(method)
        d['valid']=d.scaled.between(.2,4.) & d.weight.gt(0) & np.isfinite(d.weight)
        qc.append([age,method,s,len(d),d.valid.sum(),d.scaled.median(),d.weight[d.valid].median()])
        d['weight']=d.weight.where(d.valid,0.)
        ancillary=ancillary.merge(d[['chrom','start','weight','valid','scaled']].rename(
            columns={n:f'{s}_{n}' for n in ['weight','valid','scaled']}),
            on=['chrom','start'],validate='one_to_one',how='left')
    assert not ancillary.isna().any().any()
    ancillary['valid']=ancillary.clean.to_numpy()&ancillary[[s+'_valid' for s in SAMPLES]].all(axis=1).to_numpy()
    print('valid bins across all libraries and blacklists',ancillary.valid.sum(),'/',len(ancillary))
    return ancillary,pd.DataFrame(qc,columns=['age','method','sample','n_autosomes','n_valid_library','median_scaled','median_weight'])

def expected(b,w,ok):
    """Within a chromosome, include zero-count pixels at every usable genomic distance."""
    n=len(w)
    assert len(b)==n
    # Strided views pair every bin i with i+d. Padding excludes clipped edge pixels.
    vw=np.lib.stride_tricks.sliding_window_view(np.pad(w,(0,DMAX)),DMAX+1)
    vz=np.lib.stride_tricks.sliding_window_view(np.pad(ok,(0,DMAX)),DMAX+1)
    denom=(vz&ok[:,None]).sum(axis=0,dtype=np.int64)
    num=np.einsum('ij,ij,i->j',b,vw,w,dtype=np.float64,optimize=False)
    assert np.all(denom>0)
    y=num/denom
    assert np.all(np.isfinite(y)) and y.min()>0
    return y,denom

def matrix(b,w,ev,valid,i):
    """Each promoter has a row. Columns represent genomic offsets from its 5 kb bin."""
    n=len(b)
    x=i[:,None]
    y=x+OFFSETS[None,:]
    assert (x>=0).all() and (x<n).all()
    y=np.clip(y,0,n-1)
    valid3=minimum_filter1d(valid.astype(int),3,mode='constant',cval=0).astype(bool)
    take=valid3[x]&valid3[y]&PAIR
    one=np.zeros(take.shape,dtype=np.float32)
    three=np.zeros_like(one)
    for a in [-1,0,1]:
        t=(x+a).clip(0,n-1)
        for h in [-1,0,1]:
            p=(y+h).clip(0,n-1)
            d=np.abs(p-t)
            scores=b[np.minimum(t,p),d]*w[t]*w[p]/ev[d]
            if a==0 and h==0: one[:]=scores
            three+=scores/9
    # Common validity makes the two widths comparable. Values at invalid pixels
    # remain missing so no computation can silently count them as a zero.
    one[~take]=np.nan
    three[~take]=np.nan
    return one,three

def verify_chromosome(b,w,ok,ev,i,one,three):
    rng=np.random.default_rng(85521)
    for d in [3,7,83,188,240,391]:
        usable=np.flatnonzero(ok[:-d]&ok[d:])
        ref=(w[usable]*w[usable+d]*b[usable,d]).mean()
        np.testing.assert_allclose(ev[d],ref,rtol=1e-10)
    pairs=np.argwhere(np.isfinite(one))
    for u,v in pairs[rng.choice(len(pairs),size=min(15,len(pairs)),replace=False)]:
        j=i[u]+OFFSETS[v]
        vals=[]
        for a in [i[u],i[u]+1,i[u]-1]:
            for y in [j,j+1,j-1]:
                assert ok[a] and ok[y]
                r,t=sorted((a,y))
                vals.append(w[r]*w[t]*b[r,t-r]/ev[t-r])
        np.testing.assert_allclose([one[u,v],three[u,v]],[vals[0],np.mean(vals)],rtol=1e-6)

def build(age,method):
    bins=pd.read_parquet(CACHE/'bins.parquet')
    g=pd.read_parquet(CACHE/'annotated_genes.parquet')
    assert g.index.equals(pd.RangeIndex(len(g)))
    meta,qc=covariates(age,method,bins)
    tsv(qc,f'coverage_{age}_{method}.tsv')
    meta.to_parquet(STUDY/f'{age}_{method}_weights.parquet',index=False)
    result=[np.lib.format.open_memmap(path_oe(age,method,k),mode='w+',dtype=np.float32,
                    shape=(len(g),len(OFFSETS),len(SAMPLES))) for k in [1,3]]
    rows=[]
    for chrom in AUTOS:
        d=meta.loc[meta.chrom.eq(chrom)]
        assert (d.start.to_numpy()==RES*np.arange(len(d))).all()
        ok=d.valid.to_numpy()
        ix=np.flatnonzero(g.chrom.eq(chrom))
        i=g.tbin.to_numpy(dtype=np.int32)[ix]
        for sample,s in enumerate(SAMPLES):
            b=np.load(map_path(age,s,chrom),mmap_mode='r')
            w=d[s+'_weight'].to_numpy()*ok
            ev,denom=expected(b,w,ok)
            rows.append(pd.DataFrame({'age':age,'sample':s,'chrom':chrom,'distance_bp':np.arange(len(ev))*RES,
                                      'expected':ev,'n_valid':denom}))
            one,three=matrix(b,w,ev,ok,i)
            verify_chromosome(b,w,ok,ev,i,one,three)
            result[0][ix,:,sample]=one
            result[1][ix,:,sample]=three
        print(age,method,chrom,'promoters',len(ix),'with valid contacts',np.isfinite(one).any(axis=1).sum())
    for out in result:
        out.flush()
        valid=np.isfinite(out[:,:,0])
        for j in range(1,6): assert np.array_equal(valid,np.isfinite(out[:,:,j]))
    tsv(pd.concat(rows,ignore_index=True),f'expected_{age}_{method}.tsv.gz')

if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('age',choices=AGES)
    parser.add_argument('method',choices=['raw','vc','ice'])
    args=parser.parse_args()
    info()
    build(args.age,args.method)
