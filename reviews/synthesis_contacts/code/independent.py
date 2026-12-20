# reviews/synthesis_contacts/code/independent.py
"""Recount real Hi-C examples without importing the main analysis."""
import os
import sys
from pathlib import Path
import threading
import multiprocess
# As in reviews/opus_audit/astra_trans/code/verify_cooler.py, the read-only
# process-shared lock directory is unnecessary for this single-process check.
multiprocess.Lock=threading.Lock

import cooler
import numpy as np
import pandas as pd
import scipy
from scipy.optimize import minimize

OUT=Path(__file__).resolve().parents[1]
W=Path(os.environ['WORK'])/'retained'
GRID=pd.read_table(OUT/'data/grid.tsv.gz')
BINS=['hub','hub_joint','ordinary','ac_top','early_hub']
C=[f'chr{i}' for i in range(1,20)]
G=GRID[BINS].to_numpy(bool)
CODES=GRID.chrom.to_numpy()
OK=GRID.valid.to_numpy(bool)
RECS=[]


def verify(row,attr,actual,tol=1.e-8):
    expected=float(row[attr])
    err=abs(actual-expected)/max(1.,abs(expected))
    if err>tol: raise ValueError(row,attr,actual,expected,err)
    label=row.name
    RECS.append([*label,attr,expected,actual,err])


def short(s,name,clr,idx,scale):
    """Sum 25 raw 5 kb cells for each tested 25 kb pair. Check 3 panels at all loci."""
    for c in C:
        use=np.flatnonzero(CODES==c)
        b=np.load(W/'contacts/maps'/f'{name}_{c}.npy',mmap_mode='r')
        p=np.arange(5)
        x=G[use]; w=scale[use]
        for k in ['hub','hub_joint','ordinary']:
            q=x[:,BINS.index(k)]
            first,offset=np.where(q[:,None]&np.column_stack(
                [np.pad(q[d:],(0,d)) for d in range(4,40)]))
            second=first+offset+4
            i=5*first[:,None,None]+p[None,:,None]
            j=5*second[:,None,None]+p[None,None,:]
            v=b[i,j-i].sum(axis=(1,2))
            for scheme,count in [('raw',v.sum()),('balanced',np.sum(v*w[first]*w[second]))]:
                row=idx.loc[(name,'short',c,c,scheme,k)]
                verify(row,'observed',count)
                verify(row,'n_pairs',len(first))


def trans(name,clr,idx,median):
    """Use Cooler on two chromosome pairs in every sample, summing the entire masked subrectangle."""
    for c1,c2 in [('chr11','chr15'),('chr18','chr19')]:
        a=CODES==c1; b=CODES==c2
        i=G[a&OK];j=G[b&OK]
        for scheme,balance,k in [('raw',False,1),('balanced','GW_ICE',median**2)]:
            tile=clr.matrix(balance=balance).fetch(c1,c2)
            z=tile[np.ix_(OK[a],OK[b])]/k
            assert np.isfinite(z).all()
            for col,panel in enumerate(BINS):
                row=idx.loc[(name,'trans',c1,c2,scheme,panel)]
                x=z[np.ix_(i[:,col],j[:,col])]
                verify(row,'n_pairs',x.size)
                verify(row,'observed',x.sum())
                verify(row,'uniform',x.size*z.mean())
                verify(row,'conditional',z[i[:,col],:].sum()*z[:,j[:,col]].sum()/z.sum())


def independently_fit(i,j,v,n):
    """Fit cis model by minimizing the log-linear dual with L-BFGS after profiling diagonals."""
    delta=j-i
    by_dist=np.bincount(delta,weights=v)
    index=by_dist>0
    rows=np.bincount(i,weights=v,minlength=n)+np.bincount(j,weights=v,minlength=n)
    assert np.all(rows>=0)
    eligible=(rows[i]>0)&(rows[j]>0)&index[delta]
    ii,jj=i[eligible],j[eligible]
    dd=jj-ii

    def expected(a):
        eu=np.exp(a[ii]+a[jj])
        sum_exp=np.bincount(dd,weights=eu,minlength=len(by_dist))
        rate=np.divide(by_dist,sum_exp,where=index,out=np.zeros_like(by_dist))
        return eu*rate[dd],sum_exp

    def dual(a):
        e,z=expected(a)
        value=np.dot(np.log(z[index]),by_dist[index])-np.dot(a,rows)
        grad=np.bincount(ii,weights=e,minlength=n)+np.bincount(jj,weights=e,minlength=n)-rows
        return value,grad
    sol=minimize(dual,np.zeros(n),jac=True,method='L-BFGS-B',
                 options={'ftol':1.e-15,'gtol':1.e-7,'maxiter':500})
    if not sol.success: raise ArithmeticError(sol.message)
    est=np.zeros_like(v)
    est[eligible]=expected(sol.x)[0]
    print('L-BFGS fit',len(i),'pairs',sol.nit,'iterations','max gradient / mean margin',np.abs(sol.jac).max()/rows.mean())
    assert np.abs(sol.jac).max()/rows.mean()<1.e-4
    return est


def cis_reference(name,clr,idx,median):
    """Explicitly enumerate chromosome 19 pairs, including zeros and long offsets."""
    c='chr19'; a=CODES==c
    tile=clr.matrix(balance='GW_ICE').fetch(c,c)/median**2
    n=len(tile)
    eligible=(OK[a][:,None]&OK[a][None,:])
    i,j=np.where(np.triu(eligible,k=4))
    for band,lo,hi in [('short',4,40),('middle',40,120),('long',120,n)]:
        ix=((j-i)>=lo)&((j-i)<hi)
        left,right=i[ix],j[ix]
        v=tile[left,right]
        fit=independently_fit(left,right,v,n)
        gap=right-left
        cnt=np.bincount(gap,weights=v)
        freq=np.bincount(gap)
        u=cnt[gap]/freq[gap]
        for k,panel in enumerate(BINS):
            pair=G[a,k][left]&G[a,k][right]
            row=idx.loc[(name,band,c,c,'balanced',panel)]
            verify(row,'observed',v[pair].sum())
            verify(row,'uniform',u[pair].sum())
            verify(row,'conditional',fit[pair].sum(),tol=2.e-5)


if __name__=='__main__':
    print(sys.version, 'Cooler',cooler.__version__,'pandas',pd.__version__,'NumPy',np.__version__,'SciPy',scipy.__version__)
    samples=list(pd.read_table(OUT.parents[1]/'investigations/nuclear/results/lab25_sources.tsv')['sample'])
    assert len(set(samples))==12
    for name in samples:
        path=OUT/f'data/{name}_blocks.tsv.gz'
        idx=pd.read_table(path).set_index(['sample','band','chr_a','chr_b','scheme','panel']).sort_index()
        clr=cooler.Cooler(str(W/'nuclear/lab25'/(name+'.cool')))
        b=clr.bins()[:]
        assert np.array_equal(b.chrom.astype(str),CODES) and np.array_equal(b.start,GRID.start)
        w=b.GW_ICE.to_numpy()
        med=np.median(w[np.isin(CODES,C)&np.isfinite(w)&(w>0)])
        short(GRID,name,clr,idx,w/med)
        trans(name,clr,idx,med)
        if name in ['adult_ctrl_M1','P13_mut_M3']:
            cis_reference(name,clr,idx,med)
        print('Checked',name,flush=True)
    out=pd.DataFrame(RECS,columns=['sample','band','chr_a','chr_b','scheme','panel','which','original','check','error'])
    print(out.groupby(['band','which']).error.agg(['size','max']))
    out.to_csv(OUT/'checks/recount.tsv.gz',sep='\t',index=False,compression={'method':'gzip','mtime':0})
