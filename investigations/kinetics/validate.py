# investigations/kinetics/validate.py
"""Independent rate-equation checks, including the near-degenerate case that failed with triangular expm."""
from flows import *
from scipy.linalg import expm
from scipy.integrate import solve_ivp
import scipy


def check():
    print('scipy',scipy.__version__,'numpy',np.__version__)
    test()
    x=np.array([38.,50.,12.])
    for kind in ORDER:
        # Reconstruct the discrepancy observed during initial validation.
        p=Path(kind,1.,1.)
        q,status=fit(x,p.predict(x,1.),kind)
        a,b=q.first,q.second
        gen=np.array([[-a,0,0],[a,-b,0],[0,b,0]])
        init=x[ORDER[kind]]
        primary=profile(init,a,b,5.)
        ref=expm(gen*5.)@init
        # A permutation of the states gives a non-triangular representation of the same generator.
        perm=np.eye(3)[[1,0,2]]
        full=perm.T@expm(perm@gen@perm.T*5.)@perm@init
        direct=solve_ivp(lambda t,y:gen@y,[0.,5.],init,rtol=1.e-12,atol=1.e-14,method='DOP853')
        assert direct.success
        print(kind,'rates',repr(a),repr(b),'expm total',ref.sum(),'nontriangular total',full.sum(),
              'expm max discrepancy',np.max(np.abs(primary-ref)),'IVP discrepancy',np.max(abs(primary-direct.y[:,-1])))
        np.testing.assert_allclose(primary,full,atol=1.e-9)
        np.testing.assert_allclose(primary,direct.y[:,-1],atol=1.e-9)
    rng=np.random.default_rng(600381)
    for kind in ORDER:
        for i in range(120):
            x=rng.dirichlet([3.,4.,1.5])*100
            a,b=np.exp(rng.uniform(-3.,2.,2))
            t=rng.uniform(.02,1.8)
            p=Path(kind,a,b)
            p.matrix_check(x,t)
            y=p.predict(x,1.)
            q,flag=fit(x,y,kind)
            assert flag=='fitted'
            np.testing.assert_allclose([a,b],[q.first,q.second],atol=1.e-8,rtol=1.e-7)
    print('240 independent numerical integrations at varying compositions and rate checks passed')


if __name__=='__main__':check()
