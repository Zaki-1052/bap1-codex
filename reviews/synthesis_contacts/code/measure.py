# reviews/synthesis_contacts/code/measure.py
"""Measure all contacts connecting fixed bins in each library, including zero cells."""
import argparse
from concurrent.futures import ProcessPoolExecutor
import time
import resource

import h5py
import numpy as np
import pandas as pd
from anchors import AUTO, BANDS, FIELDS, MAP, OUT, PANELS, SAMPLE, grid, hash_file, weights
from pair_model import Diagonals, trans_expected

NUMERIC=['observed','uniform','conditional','n_pairs','universe_observed','universe_n_pairs']


def summarize(store,label,band,ca,cb,scheme,obs,u,e,pairs,tot,nall):
    assert np.isfinite([obs,u,e,pairs]).all() and np.min(obs)>=0.
    assert (u>=0).all() and (e>=0).all()
    # Every calculation includes a panel containing all valid bins as a conservation check.
    np.testing.assert_allclose([obs[-1],u[-1],e[-1]],[tot]*3,rtol=2.e-8,atol=1.e-7)
    assert pairs[-1]==nall
    for col,name in enumerate(PANELS):
        store.append([label,band,ca,cb,scheme,name,obs[col],u[col],e[col],int(pairs[col]),tot,int(nall)])


def local_counts(name,scheme,src,d,targets,labels,codes,nb,store,fitlog):
    """Accumulate O, E(distance), E(distance and endpoint margins) within one chromosome."""
    chrom,xx,yy,v,source_chr=src
    n=len(d)
    gaps=yy-xx
    assert np.all((gaps>=4)&(gaps<n))
    diag=Diagonals(n)
    possible=diag.addressable(targets)
    groupcode=codes[xx]*nb+codes[yy]
    for band,(lo,hi) in BANDS.items():
        if hi is None: hi=n
        ok=(gaps>=lo)&(gaps<hi)
        u=v[ok]; total=u.sum()
        mtx=np.bincount(groupcode[ok],weights=u,minlength=nb**2).reshape(nb,nb)
        obs=((mtx@labels)*labels).sum(axis=0)
        x=xx[ok]; y=yy[ok]
        marginals=np.bincount(x,weights=u,minlength=n)+np.bincount(y,weights=u,minlength=n)
        t=np.bincount(gaps[ok],weights=u,minlength=n)
        allpairs=possible[:,-1]
        assert not (t[allpairs==0]>0).any()
        uniform_per_pair=np.divide(t,allpairs,out=np.zeros(n),where=allpairs>0)
        uniform=uniform_per_pair@possible
        # Fit separately at each genomic scale. Margins include all partners in that interval.
        w,theta,fit=diag.fit(t,marginals)
        fits=diag.product_sums(w[:,None]*targets)
        # Group-specific pairs are impossible on offsets with no valid group pairs.
        np.testing.assert_allclose(fits[possible==0],0,atol=1.e-7)
        fits[possible==0]=0
        assert np.all(fits>=-1.e-7)
        expected=theta@fits
        opportunities=possible[lo:hi].sum(axis=0)
        summarize(store,name,band,chrom,chrom,scheme,obs,uniform,expected,opportunities,
                  total,allpairs[lo:hi].sum())
        fitlog.append(dict(sample=name,chrom=chrom,scheme=scheme,band=band,
                           nonzero_diagonals=int((t>0).sum()),nonzero_margins=int((marginals>0).sum()),
                           max_w=w.max(),**fit))


def one(name):
    start=time.monotonic()
    fpath=MAP/(name+'.cool')
    d=pd.read_csv(OUT/'data/grid.tsv.gz',sep='\t')
    refs=pd.read_table(OUT/'checks/map_sources.tsv')
    digest=refs.loc[refs.path.str.endswith('/lab25/'+name+'.cool'),'sha256'].item()
    assert hash_file(fpath)==digest
    good=d.valid.to_numpy()
    target=d[PANELS+['valid']].to_numpy(dtype=bool)
    # Marginalizing in this category table is exact for every group's O, U and M.
    labels,codes=np.unique(target,axis=0,return_inverse=True)
    labels=labels.astype(float)
    codes=codes.astype(np.int32)
    nb=len(labels)
    store=[]; fitlog=[]
    qc={'sample':name,'nnz':0,'count':0,'cis':0}
    with h5py.File(fpath,'r') as f:
        assert np.all(grid(f).to_numpy()==d[FIELDS].to_numpy())
        w=weights(f,d)
        assert np.isfinite(w[good]).all() and np.all(w[good]>0)
        chrom=f['bins/chrom'][:].astype(np.int32)
        names=f['chroms/name'].asstr()[:]
        nchr=len(names)
        groups=np.bincount(chrom[good]*nb+codes[good],minlength=nchr*nb).reshape(nchr,nb)
        assert np.array_equal(groups.sum(axis=1),np.bincount(chrom[good],minlength=nchr))
        rows=f['indexes/bin1_offset'][:]
        ch=f['indexes/chrom_offset'][:]
        assert np.all(np.diff(rows)>=0) and rows[-1]==f.attrs['nnz'] and ch[-1]==len(d)
        for arm,c in enumerate(names):
            begin=ch[arm]; end=ch[arm+1]
            assert np.all(chrom[begin:end]==arm)
            sl=slice(rows[begin],rows[end])
            i=f['pixels/bin1_id'][sl].astype(np.int32)
            j=f['pixels/bin2_id'][sl].astype(np.int32)
            v=f['pixels/count'][sl]
            assert (i>=begin).all() and (i<end).all() and (j>=i).all() and (v>0).all()
            qc['nnz']+=len(v)
            qc['count']+=int(v.sum(dtype=np.int64))
            qc['cis']+=int(v[j<end].sum(dtype=np.int64))
            if c not in AUTO: continue
            valid=good[i]&good[j]
            cis=valid&(j<end)&(j-i>=4)
            trans=valid&(j>=end)
            lx=i[cis]; ly=j[cis]; local_raw=v[cis].astype(float)
            tx=i[trans]; ty=j[trans]; distal_raw=v[trans].astype(float)
            del i,j,v,valid,cis,trans
            idx=slice(begin,end)
            g=groups[arm].sum()
            keys=(chrom[ty]*nb+codes[tx])*nb+codes[ty]
            for scheme in ['balanced','raw']:
                if scheme=='balanced':
                    local=local_raw*w[lx]*w[ly]
                    distal=distal_raw*w[tx]*w[ty]
                else:
                    local,distal=local_raw,distal_raw
                urange=(c,lx-begin,ly-begin,local,arm)
                local_counts(name,scheme,urange,d.iloc[idx],target[idx],labels,codes[idx],nb,store,fitlog)
                block=np.bincount(keys,weights=distal,minlength=nchr*nb*nb).reshape(nchr,nb,nb)
                for bb,b in enumerate(names):
                    if bb<=arm or b not in AUTO: continue
                    mat=block[bb]
                    obs,uniform,conditional,pairs=trans_expected(mat,labels,groups[arm],groups[bb])
                    summarize(store,name,'trans',c,b,scheme,obs,uniform,conditional,pairs,
                              mat.sum(),g*groups[bb].sum())
                del block,local,distal
            del keys,tx,ty,distal_raw,lx,ly,local_raw
            print('Measured',name,c,round(time.monotonic()-start,1),'s',flush=True)
    assert [qc['nnz'],qc['count'],qc['cis']]==[int(y) for y in pd.read_table(
        OUT.parents[1]/'investigations/nuclear/results/lab25_depth.tsv').set_index('sample').loc[name,['pixels','total','cis']]]
    out=pd.DataFrame(store,columns=['sample','band','chr_a','chr_b','scheme','panel',*NUMERIC])
    assert len(out)==(171+3*19)*2*len(PANELS)
    expected=pd.read_table(OUT/'results/support.tsv').set_index(['panel','band']).sort_index()
    for scheme,subset in out.groupby('scheme'):
        opp=subset.groupby(['panel','band']).n_pairs.sum()
        assert opp.equals(expected.pairs)
    qc['margins_max']=max(r['worst'] for r in fitlog)
    qc['fits']=len(fitlog)
    qc['iter_max']=max(r['iters'] for r in fitlog)
    qc['seconds']=round(time.monotonic()-start,1)
    qc['peak_kib']=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    print('Completed',qc,flush=True)
    out.to_csv(OUT/f'data/{name}_blocks.tsv.gz',sep='\t',index=False,compression={'method':'gzip','mtime':0})
    pd.DataFrame(fitlog).to_csv(OUT/f'checks/{name}_fits.tsv',sep='\t',index=False)
    pd.DataFrame([qc]).to_csv(OUT/f'checks/{name}_verify.tsv',sep='\t',index=False)
    return qc


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('samples',nargs='*')
    p.add_argument('--jobs',type=int,choices=[1,2,3],default=1)
    args=p.parse_args()
    tests=args.samples or SAMPLE
    assert set(tests)<=set(SAMPLE) and len(tests)==len(set(tests))
    if args.jobs>1:
        with ProcessPoolExecutor(max_workers=args.jobs) as pool:
            result=list(pool.map(one,tests))
    else:
        result=[one(n) for n in tests]
    print(pd.DataFrame(result).to_string(index=False))
