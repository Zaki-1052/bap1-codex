# investigations/gene_contacts/code/scale_bound_check.py
"""Independent check of the arithmetic of the joint contrast set on archived weights."""
import time
import numpy as np
import pandas as pd
from scipy.optimize import minimize_scalar,linprog
from scale_change import materials
from inputs import read,save,TARGET
from scale_joint import solve

def dual(x,w,target):
    # Dual of the maximum within-gene contrast subject to a fixed between-gene contrast.
    # At price p per unit of the required first contrast, take all positive surplus.
    ix=np.argsort(-x)
    use=(x[ix[:-1]]>x[ix[1:]])
    steps=-np.diff(x[ix])[use]
    v=w[ix].cumsum(axis=0)[:-1][use]*steps[:,None]
    def objective(p):
        return p*target+np.maximum(v[:,1]-p*v[:,0],0.).sum()
    r=minimize_scalar(objective,method='brent',options={'xtol':1.e-12})
    assert r.success
    return r.fun

def tests():
    s,c,_=materials()
    tab=read(TARGET/'scale_weights.parquet')
    rows=[]
    for name in ['ac20','P21ratio']:
        q=tab[tab.reference.eq(name)].copy().reset_index(drop=True)
        assert q[['gene','start','chrom']].equals(s[['gene','start','chrom']])
        for local in ['all','top']:
            wt=q[['between','within']].to_numpy(float)
            if local=='top':
                wt[wt[:,0]<=0,1]=0
                wt[:,1]/=np.maximum(0,wt[:,1]).sum()
            for k in ['H','F','T','S']:
                x=c[k][:,8:12].mean(1)
                y=c[k][:,12:16].mean(1)
                a=solve(x,y,wt)
                print(name,local,k,'control',x@wt,'mutant',y@wt,'min / max',a['joint_low'],a['joint_high'],flush=True)
                if a['between_feasible']:
                    for sign,key in [(1,'joint_high'),(-1,'joint_low')]:
                        v=dual(x,wt*[1,sign],y@wt[:,0])*sign
                        np.testing.assert_allclose(a[key],v,atol=1e-7)
                        a['dual_'+key]=v
                rows.append(dict(reference=name,local=local,mark=k,**a))
    save(pd.DataFrame(rows),'scale_dual.tsv')
    print('dual checks passed',flush=True)
    # Small tied inputs compared with the LP in the original ordered values.
    rng=np.random.default_rng(39017)
    count=0
    for n in [15,60,90]:
        for _ in range(24):
            x=np.sort(rng.integers(0,50,size=n)).astype(float)
            w=rng.normal(size=(n,2))
            w-=w.mean(axis=0)
            y=np.cumsum(np.r_[0,rng.random(n-1)*np.diff(x)])
            z=solve(x,y,w)
            assert z['joint_feasible']
            mat=np.diff(np.eye(n),axis=0)
            for sign,key in [(-1,'joint_high'),(1,'joint_low')]:
                r=linprog(sign*w[:,1],A_ub=np.vstack([mat,-mat]),b_ub=np.r_[np.diff(x),np.zeros(n-1)],
                          A_eq=w[:,0][None,:],b_eq=[w[:,0]@y],bounds=(0.,100.),method='highs')
                assert r.success
                np.testing.assert_allclose(z[key],sign*r.fun,atol=1.e-7)
                count+=1
    print('direct checks passed',count)

if __name__=='__main__':
    tests()
