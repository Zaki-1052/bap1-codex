# research/reviews/synthesis_activity/code/bounds.py
"""Tight weighted mean-ratio bounds under monotone, nonexpanding transforms."""
from itertools import product
import numpy as np
from scipy.optimize import linprog


def support(x,a,b):
    """Represent equal control intensities only once."""
    keep = (a+b)>0
    x,idx = np.unique(x[keep],return_inverse=True)
    if (x<0).any() or x[-1]<=0 or not np.isfinite(x).all():
        raise ValueError('invalid support')
    a = np.bincount(idx,weights=a[keep])
    b = np.bincount(idx,weights=b[keep])
    if a[x>0].sum()<=0 or b[x>0].sum()<=0:
        raise ValueError('one of the groups has no positive support')
    return x,a,b


def maximize(x,a,b):
    """Maximize a.f / b.f over f_i <= f_{i+1} <= f_i * x_{i+1}/x_i on x>0.

    Normalize f at the smallest positive x to 1. At x=0 its value may be anywhere
    in [0,1]. Starting at t=1, optimize (a-t*b).f exactly by recursion from the
    largest x. Update t to the ratio achieved at that vertex until unchanged.
    """
    start = int(x[0]==0.)
    ratios = (x[start+1:]/x[start:-1]).tolist()
    f = np.ones_like(x,dtype=float)
    t = 1.0
    for _ in range(100):
        w = (a-t*b).tolist()
        tail = w[-1]
        for k in range(len(w)-1,start,-1):
            r = ratios[k-1-start] if tail>0 else 1.
            f[k] = r
            tail = w[k-1]+r*tail
        f[start+1:] = f[start+1:].cumprod()
        if start:
            f[0] = float(w[0]>0)
        new = float(a@f / (b@f))
        if abs(new-t) <= 1.e-11 * max(1.,new):
            assert (np.diff(f)>=-1.e-9).all()
            unit = f[start:]/x[start:]
            assert (unit[1:]<=unit[:-1]*(1+1.e-10)).all()
            return new
        t = new
    raise ArithmeticError('fractional optimization did not converge')


def limits(x,a,b):
    x,a,b = support(x,a,b)
    lo,hi = 1/maximize(x,b,a),maximize(x,a,b)
    assert lo<=min(1.,(a@x)/(b@x))+1e-8 and hi>=max(1.,(a@x)/(b@x))-1e-8
    return np.log2([lo,hi])


def exhaustive(x,a,b):
    """Independent enumeration of all growth/no-growth choices including 0."""
    start = int(x[0]==0)
    choices = []
    for bits in product([0,1],repeat=len(x)-1):
        y = np.ones_like(x,dtype=float)
        if start:
            y[0] = bits[0]
        for j in range(start+1,len(y)):
            y[j] = y[j-1]*((x[j]/x[j-1])**bits[j-1])
        choices.append(float((a@y)/(b@y)))
    return np.log2([min(choices),max(choices)])


def constrained_lp(x,a,b):
    """Independent linear program, normalizing b.f = 1 instead."""
    import scipy.sparse as sp
    n = len(x)
    mono = sp.diags([np.ones(n-1),-np.ones(n-1)],[0,1],shape=(n-1,n))
    retention = sp.diags([-x[1:],x[:-1]],[0,1],shape=(n-1,n))
    mat = sp.vstack((mono,retention),format='csr')
    scale = max(a.max(),b.max())
    def run(sign):
        sol = linprog(sign*a/scale, A_ub=mat,b_ub=np.zeros(2*(n-1)),
                      A_eq=b[None,:]/scale,b_eq=[1.],bounds=(0,None),method='highs',
                      options={'dual_feasibility_tolerance':1.e-9,
                               'primal_feasibility_tolerance':1.e-9})
        if not sol.success:
            raise RuntimeError(sol.message)
        return sign*sol.fun
    return np.log2([run(1.),run(-1.)])


def test():
    rng = np.random.default_rng(584734)
    err = []
    for i in range(160):
        x = np.sort(rng.uniform(0.01,25,8))
        if i%2: x[0]=0
        a = rng.dirichlet(np.ones(len(x)))
        b = rng.dirichlet(np.ones(len(x)))
        if i%3:
            a[4:]=0
            b[:4]=0
            rng.shuffle(a)
            rng.shuffle(b)
            a /= a.sum()
            b /= b.sum()
        r = limits(x,a,b)
        er = [np.max(np.abs(r-z)) for z in (exhaustive(x,a,b),constrained_lp(x,a,b))]
        err.append(er)
        # Known admissible shapes, including uniform and zero backgrounds.
        for y in [x, np.sqrt(x),np.full_like(x,2),np.minimum(x,4.), (3+x)**.65]:
            t = np.log2((a@y)/(b@y))
            assert r[0]-1.e-9<=t<=r[1]+1.e-9
    print('160 independent tests including x=0 and disjoint support.')
    print('Max absolute log2 deviation vs exhaustive, linear program:',np.max(err,axis=0))
    assert np.max(err)<1.e-7
    x,a,b = np.array([1.,2.,4.]),np.array([0.,0.,1.]),np.array([1.,0.,0.])
    np.testing.assert_allclose(limits(x,a,b),[0.,2.])
    np.testing.assert_allclose(limits(x,b,a),[-2.,0.])
    np.testing.assert_allclose(limits(np.ones_like(x),a,b),[0.,0.])
    print('Simple supports and nulls passed.')


if __name__=='__main__':
    test()
