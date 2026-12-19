# investigations/state_mixture/code/feasible.py
"""Bound normal mixture changes using homogeneous linear inequalities."""
from model import *
from scipy.optimize import linprog, OptimizeWarning
import warnings
from scipy.optimize._highspy import _core as native
from heapq import heappush, heappop

# SciPy passes "threads" through to its bundled HiGHS even though this public wrapper
# does not expose that option explicitly. Leave its warning in the execution log.
assert hasattr(native.HighsOptions(),'threads')
SETTINGS = dict(threads=1,primal_feasibility_tolerance=1e-8,dual_feasibility_tolerance=1e-8)
TOL = 1.e-6
ANNOUNCED = False


def lp(a,f,g,allow_empty=False,maximize=True):
    """Optimize f@v with nonnegative v, a@v<=0 and g@v=1."""
    assert a.shape[1]==len(f)==len(g) and np.isfinite(a).all()
    if allow_empty:
        # Minimize the greatest constraint violation. Near the bisection boundary a
        # direct yes/no feasibility test sometimes gave HiGHS status 15 (unknown).
        n = len(f)
        sol = lp(np.c_[a,-np.ones(len(a))],np.r_[np.zeros(n),1.],np.r_[g,0.],
                 maximize=False)
        return sol[:-1] if sol[-1]<=2.e-8 else None
    fun = -f if maximize else f
    global ANNOUNCED
    with warnings.catch_warnings():
        if ANNOUNCED:
            warnings.filterwarnings('ignore',message="Unrecognized options detected: .*threads.*passed to HiGHS verbatim",
                                    category=OptimizeWarning)
        result = linprog(fun,A_ub=a,b_ub=np.zeros(len(a)),A_eq=g[None,:],b_eq=[1],
                         bounds=(0,None),method='highs-ds',options=SETTINGS)
        ANNOUNCED = True
        if result.status==4:
            print('Dual simplex retry using interior point:',result.message,flush=True)
            result = linprog(fun,A_ub=a,b_ub=np.zeros(len(a)),A_eq=g[None,:],b_eq=[1],
                             bounds=(0,None),method='highs-ipm',options=SETTINGS)
    if not result.success:
        raise RuntimeError(result.message)
    x = result.x
    if x.min()<-TOL or np.max(a@x)>TOL or abs(g@x-1.)>TOL:
        raise ArithmeticError('Inconsistent LP solution')
    return x


def alpha_rows(R,lo,hi):
    """Each profile row has its own multiplicative recovery factor, canceled by division."""
    low = np.exp2(lo)[:,None]
    high = np.exp2(hi)[:,None]
    return np.r_[np.c_[-high*R,R],np.c_[low*R,-R]]


def common_rows(classes,base,fixed):
    c = len(classes)
    one = np.ones(c)
    e = state_mask(classes,'earlier')
    adult = state_mask(classes,GC)
    constraints = []
    if base=='dominant':
        constraints.extend([np.r_[.70*one-adult,np.zeros(c)],np.r_[e-.02*one,np.zeros(c)]])
    elif base=='adult':
        constraints.append(np.r_[e,np.zeros(c)])
    elif base=='pure':
        constraints.append(np.r_[one-adult,np.zeros(c)])
    elif base=='half':
        constraints.append(np.r_[.5*one-adult,np.zeros(c)])
    elif base!='free':
        raise ValueError(base)
    if fixed:
        constraints.extend([np.r_[one,-one],np.r_[-one,one]])
    return np.array(constraints).reshape(-1,2*c)


def at(values):
    return np.array(values,dtype=float)


class System:
    """The first half is a control mixture, the second an optionally rescaled mutant mixture."""
    def __init__(self, d, classes, base='free', fixed=False, rule='marginal'):
        self.d = d
        self.classes = classes
        self.n = len(classes)
        self.base = base
        self.fixed = fixed
        self.r = d[classes].to_numpy()
        self.y = d.effect.to_numpy()
        self.u = uncertainty(d,rule)
        self.const = common_rows(classes,base,fixed)
        self.one = np.ones(self.n)
        self.z = np.zeros(self.n)
        self.norm = np.r_[self.one,self.z]
        self.both = np.r_[self.one,self.one]
        self.norm_m = np.r_[self.z,self.one]

    def coefficients(self,slack=0.):
        return np.r_[self.const,alpha_rows(self.r,self.y-self.u-slack,self.y+self.u+slack)]

    def sample(self,slack=0.):
        return lp(self.coefficients(slack),self.both,self.norm,allow_empty=True)

    def check(self,x,slack=0.):
        c,m = self.unpack(x)
        out = expected(self.r,c,m)
        assert np.all(np.abs(out-self.y)<=slack+self.u+2.e-5)
        return out

    def minimum(self):
        x = self.sample(0.)
        if x is not None:
            self.check(x)
            return 0.,x
        lo = 0.
        hi = max(.25,float(np.abs(self.y).max())+.01)
        x = self.sample(hi)
        assert x is not None
        while hi-lo>1.e-5:
            mid = (hi+lo)/2
            fit = self.sample(mid)
            if fit is not None:
                hi,x = mid,fit
            else:
                lo = mid
        self.check(x,hi)
        return hi,x

    def unpack(self,x):
        c,m = np.split(x,2)
        return c/c.sum(),m/c.sum()


def optimize_ratio(a,ref,maximum=True):
    """Linear fractional objective via normalization p @ c = 1."""
    ref = at(ref)
    z = np.zeros(len(ref))
    x = lp(a,np.r_[z,ref],np.r_[ref,z],maximize=maximum)
    c,m = np.split(x,2)
    assert ref@c>0 and ref@m>0
    return float(np.log2(ref@m/(ref@c))), x


def log_ratio(x,p):
    c,m = np.split(x,2)
    return float(np.log2((p@m)/(p@c)))


def bound_difference(outer_min,outer_max,solve,tolerance):
    """Global maximum of u(v)-w(v) via monotonic bounds.

    solve(h) maximizes u subject to w<=h. On w in [l,h], solve(h).u-l is an
    upper bound. An optimizer also supplies a realizable lower bound. Bisect
    only intervals still capable of improving the incumbent. This works for
    both log ATAC ratios and differences in normalized mixture weights.
    """
    queue = []
    optimum = -np.inf
    witness = None
    n = 0
    def add(lo,hi):
        nonlocal optimum,witness,n
        u,w,x = solve(hi)
        n += 1
        assert w<=hi+TOL
        if u-w>optimum:
            optimum,witness = u-w,x
        heappush(queue,(-(u-lo),lo,hi))
    add(outer_min,outer_max+2e-8)
    while queue and -queue[0][0]>optimum+tolerance:
        _,low,high = heappop(queue)
        mid = (low+high)/2
        add(low,mid)
        add(mid,high)
        if n>30000:
            raise RuntimeError('Adaptive bound did not converge')
    bound = max(optimum,-queue[0][0])+TOL
    return bound,optimum,witness,n


def bound_pair(a,p,q,tolerance=.004):
    """Upper bound for log₂(pM/pC) − log₂(qM/qC), plus an attainable example."""
    lo = optimize_ratio(a,q,False)[0]
    hi = optimize_ratio(a,q,True)[0]
    assert hi>=lo-TOL
    def solve(h):
        cap = np.r_[-np.exp2(h)*q,q]
        u,x = optimize_ratio(np.r_[a,cap[None,:]],p)
        w = log_ratio(x,q)
        return u,w,x
    return bound_difference(lo,hi,solve,tolerance)


def max_shift(a,which,positive=True,tolerance=.002):
    """Upper bound for the normalized change in a chosen class, or its negative."""
    which = np.asarray(which,float)
    assert np.isin(which,[0.,1.]).all()
    if not positive:
        # Reductions are increases in the complement.
        which = 1.-which
    c = len(which)
    z,o = np.zeros(c),np.ones(c)
    old,new,onec,onem = np.r_[which,z],np.r_[z,which],np.r_[o,z],np.r_[z,o]
    lo = old@lp(a,old,onec,maximize=False)
    hi = old@lp(a,old,onec,maximize=True)
    def solve(h):
        x = lp(np.r_[a,(old-h*onec)[None,:]],new,onem)
        return new@x/(onem@x),old@x/(onec@x),x
    return bound_difference(lo,hi,solve,tolerance)


def background(d,classes,group,free=False):
    """Minimum maximal *absolute-level* log₂ error. Optionally permit overall rescaling."""
    observed = d[group].to_numpy()
    r = d[classes].to_numpy()
    n = r.shape[1]
    # Last dummy component must equal one in the homogeneous system.
    scale = np.r_[np.zeros(n),1.]
    def fit(eps):
        a = np.r_[np.c_[r,-observed*np.exp2(eps)],np.c_[-r,observed*np.exp2(-eps)]]
        if not free:
            a = np.r_[a,[np.r_[np.ones(n),-1.],np.r_[-np.ones(n),1.]]]
        return lp(a,np.zeros(n+1),scale,allow_empty=True)
    lo,hi = 0.,8.
    best = fit(hi)
    assert best is not None
    while hi-lo>1.e-5:
        mid = (hi+lo)/2
        option = fit(mid)
        if option is None:lo=mid
        else:hi,best = mid,option
    est = best[:-1]
    residuals = np.log2((r@est)/observed)
    assert np.max(np.abs(residuals))<=hi+2.e-5
    return hi,est,residuals


def validate():
    print('HiGHS',native.HIGHS_VERSION_MAJOR,native.HIGHS_VERSION_MINOR,native.HIGHS_VERSION_PATCH,SETTINGS)
    # Three-state example with exactly known weights and a non-unit overall multiplier.
    r = np.array([[4.,1.,.5],[2.,3.,1.],[1.,1.,4.],[5.,6.,3.],[4.,2.,4.],[1.,4.,4.],[9.,2.,.4]])
    c = np.array([.8,.1,.1])
    m = np.array([.55,.3,.15])*1.12
    y = expected(r,c,m)
    a = alpha_rows(r,y,y)
    u,x = optimize_ratio(a,r[-1])
    np.testing.assert_allclose(x/(x[:3].sum()),np.r_[c,m],atol=1.e-6)
    np.testing.assert_allclose(u,y[-1],atol=TOL)
    v = bound_pair(a,r[0],r[1])
    np.testing.assert_allclose(v[1],y[0]-y[1],atol=TOL)
    # With unrestricted mixtures and fixed anchor, the exact optimum is the range of
    # classwise ratios. The first and last classes also give a unit weight shift.
    b = common_rows(['P63mat','P14diff','Oligo'],'free',True)
    for j,k in [(0,1),(1,2),(4,6),(2,0)]:
        w = bound_pair(b,r[j],r[k])
        val = np.ptp(np.log2(r[j]/r[k]))
        assert w[1]-TOL<=val<=w[0]+TOL and w[0]-w[1]<.0041
    for sign in [False,True]:
        upper,opt,_,_ = max_shift(b,[1.,0.,0.],positive=sign,tolerance=.0001)
        assert opt>.999 and upper>=1.-TOL
    print('Verified known profile recovery and independent analytic extrema.')


if __name__=='__main__':
    validate()
