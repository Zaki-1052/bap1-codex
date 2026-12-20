# investigations/discordance/code/weight.py
"""Joint approximate entropy balance. Every group targets the same feature means."""
import numpy as np
from scipy.optimize import minimize
from scipy.special import softmax,logsumexp

def equalize(x,groups,ridge=.003):
    """
    Minimize summed log-mean-exp across arms. Parameter rows sum to zero,
    so each score equation balances one feature against the common average.
    Small L2 penalty allows approximate balance when overlap is weak.
    """
    labels,inv=np.unique(groups,return_inverse=True)
    narm=len(labels)
    by=[np.flatnonzero(inv==i) for i in range(narm)]
    sd=np.std(x,axis=0)
    X=(x-x.mean(axis=0))/np.where(sd>1e-7,sd,1.)
    assert np.isfinite(X).all()
    parts=[np.ascontiguousarray(X[i]) for i in by]
    def centered(theta):
        z=theta.reshape(narm,-1)
        return z-z.mean(axis=0)
    def score(theta):
        b=centered(theta)
        g=np.zeros_like(b)
        loss=0
        for j,v in enumerate(parts):
            u=v@b[j]
            u-=u.max()
            raw=np.exp(u)
            denom=raw.sum()
            w=raw/denom
            g[j]=w@v
            loss+=(v@b[j]).max()+np.log(denom/len(u))
        loss+=ridge*.5*np.dot(theta,theta)
        return loss,centered(g).ravel()+ridge*theta
    opt=minimize(score,np.zeros(narm*X.shape[1]),jac=True,method='L-BFGS-B',
                 options={'maxiter':1500,'ftol':1e-12,'gtol':1e-7,'maxcor':25})
    if not opt.success or np.max(np.abs(opt.jac))>1.e-4:
        raise ValueError((opt.message,np.max(np.abs(opt.jac))))
    fit=centered(opt.x)
    weights=np.zeros(len(groups))
    for i,pos in enumerate(by):
        weights[pos]=softmax(parts[i]@fit[i])
    mu=np.stack([weights[idx]@X[idx] for idx in by])
    mismatch=np.ptp(mu,axis=0)
    grad=mu-mu.mean(axis=0)+ridge*fit
    assert abs(grad).max()<=1e-4
    return weights,mismatch,opt.nit

def validate():
    import scipy.optimize as so
    # A second, primal optimization of entropy + quadratic distance between arm means.
    rng=np.random.default_rng(31821)
    for k in [2,3,4]:
        x=rng.normal(size=(15*k,4))
        group=np.repeat(np.arange(k),15)
        x[:,1]+=group*.4
        x=(x-x.mean(0))/x.std(0)
        ridge=.003
        w,err,n=equalize(x,group,ridge)
        def f(w):
            means=(w[:,None]*x).reshape(k,15,4).sum(1)
            d=means-means.mean(axis=0)
            value=np.sum(w*np.log(w))+.5*np.sum(d*d)/ridge
            grad=np.log(w)+1+np.sum(x*d[group],axis=1)/ridge
            return value,grad
        a=(np.arange(k)[:,None]==group[None,:]).astype(float)
        def constraint(w):return a@w-1
        ans=so.minimize(f,np.ones(15*k)/15,jac=True,method='SLSQP',constraints=[{'type':'eq','fun':constraint,'jac':lambda w:a}],
                        bounds=[(1.e-12,1.)]*(k*15),options={'ftol':1.e-12,'maxiter':1000})
        assert ans.success,ans.message
        print('primal vs dual max weight gap',k,np.abs(w-ans.x).max(),'SD gap',err.max())
        np.testing.assert_allclose(w,ans.x,atol=3e-6)
if __name__=='__main__':validate()
