# investigations/acquisition/stratified.py
"""Balance a binary group assignment on fixed strata plus quantitative covariates."""
import numpy as np
from scipy.special import expit
from scipy.sparse import csr_matrix

RIDGE=1.e-4


def fit(x,y,stratum,ridge=RIDGE):
    """Return two sets of overlap weights. Each arm sums to one if support is adequate.

    Each stratum initially contributes its smaller cell count to each arm. Drop
    cells without both arms. Fit a weighted logit with a separate intercept
    per stratum and a common slope vector. A small penalty is applied only
    to standardized slopes. Newton updates use the diagonal intercept block
    to avoid a dense design with thousands of stratum indicators.
    """
    x=np.asarray(x,float)
    y=np.asarray(y,dtype=int)
    assert np.isfinite(x).all() and set(y)=={0,1} and len(y)==len(stratum)==len(x)
    _,ids=np.unique(stratum,return_inverse=True)
    size=np.bincount(2*ids+y,minlength=2*(ids.max()+1)).reshape(-1,2)
    small=size.min(axis=1)
    start=small[ids]/size[ids,y]
    valid=start>0
    if not valid.any():raise ValueError('no strata with both arms')
    w0=start[valid]
    labels=y[valid]
    m=x[valid]
    sd=m.std(axis=0)
    z=((m-m.mean(0))[:,sd>1.e-9]/sd[sd>1.e-9])
    g=np.unique(ids[valid],return_inverse=True)[1]
    agg=csr_matrix((np.ones(len(g)),(g,np.arange(len(g)))),shape=(g.max()+1,len(g)))
    p=np.zeros(z.shape[1])
    alpha=np.zeros(agg.shape[0])
    step_num=0
    for iteration in range(80):
        eta=alpha[g]+z@p
        prob=expit(eta)
        err=w0*(prob-labels)
        grad0=agg@err
        grad1=z.T@err+ridge*p
        norm=max(np.max(np.abs(grad0)),np.max(np.abs(grad1),initial=0.))
        if norm<2.e-7:break
        weights=w0*prob*expit(-eta)
        h=agg@weights
        if np.any(h<=0):raise ArithmeticError('zero curvature')
        wz=weights[:,None]*z
        cross=agg@wz
        partial=z.T@wz+np.eye(len(p))*ridge-cross.T@(cross/h[:,None])
        step=np.linalg.solve(partial,grad1-cross.T@(grad0/h))
        offset=(grad0-cross@step)/h
        direction=offset[g]+z@step
        dev=w0@np.logaddexp(0.,(1-2*labels)*eta)+.5*ridge*(p@p)
        for j in range(32):
            scale=2.**(-j)
            beta=p-scale*step
            trial=w0@np.logaddexp(0.,(1-2*labels)*(eta-scale*direction))+.5*ridge*(beta@beta)
            if trial<dev+1.e-10:
                p=beta
                alpha=alpha-scale*offset
                step_num=iteration+1
                break
        else:raise ArithmeticError('no descent step')
    else:raise ArithmeticError(('no convergence',norm))
    weights=np.zeros((2,len(y)))
    for j in range(2):
        weights[j,valid]=w0*(labels==j)*expit(eta if j==0 else -eta)
    mass=weights.sum(axis=1)
    if mass.min()<=0:raise ArithmeticError('no overlap mass')
    weights/=mass[:,None]
    diff=weights[1]-weights[0]
    stratum_error=np.abs(agg@diff[valid]).sum()
    std_error=np.max(np.abs(diff[valid]@z),initial=0.)
    eff=1./np.sum(weights**2,axis=1)
    assert np.all(weights>=0) and not np.any(weights[0]*weights[1])
    assert np.allclose(weights.sum(1),1.)
    if norm>2e-7 or stratum_error>1.e-5:raise ArithmeticError(('inaccurate solution',norm,stratum_error))
    status='weak' if eff.min()<100 or weights.max()>.025 else 'imbalanced' if std_error>.005 else 'supported'
    info=dict(n_control=int((labels==0).sum()),n_case=int((labels==1).sum()),strata=len(alpha),
        ess_control=eff[0],ess_case=eff[1],max_weight=weights.max(),initial_mass=small.sum(),
        overlap_mass=mass.mean(),stratum_error=stratum_error,max_standardized=std_error,gradient=norm,
        variables=len(p),updates=step_num,status=status)
    return weights,info


def validate():
    """Compare to the established GLM implementation with explicit indicators."""
    import statsmodels.api as sm
    rng=np.random.default_rng(5437871)
    for n,g,k in [(301,9,5),(500,40,3),(1091,12,7),(212,2,0)]:
        x=rng.normal(size=(n,k))
        group=rng.integers(g,size=n)
        scores=rng.normal(size=g)[group]+x@rng.normal(size=k)*.4
        y=(rng.uniform(size=n)<expit(scores)).astype(int)
        weights,info=fit(x,y,group,ridge=0.)
        count=np.bincount(2*group+y,minlength=2*g).reshape(g,2)
        w0=count.min(1)[group]/count[group,y]
        i=w0>0
        labels=y[i]
        groups=np.unique(group[i],return_inverse=True)[1]
        design=np.column_stack([np.eye(1+groups.max())[groups],x[i]])
        glm=sm.GLM(labels,design,family=sm.families.Binomial(),freq_weights=w0[i])
        result=glm.fit(maxiter=150,tol=1.e-11)
        assert result.converged
        q=result.predict()
        ref=np.stack([w0[i]*q*(1-labels),w0[i]*(1-q)*labels])
        ref/=ref.sum(1)[:,None]
        np.testing.assert_allclose(ref,weights[:,i],atol=1.e-8)
        assert np.max(np.abs(weights[:,i]@design-ref@design))<1.e-7
        print(n,g,k,info['updates'],float(np.max(np.abs(ref-weights[:,i]))))
    print('Compared against statsmodels',sm.__version__)


if __name__=='__main__':validate()
