# investigations/sequence/test_moments.py
"""Verify moments by direct multinomial enumeration and known-coefficient examples."""
from cross_moments import *
from scipy.stats import multinomial


def closed(p):
    t,m,h=p
    return np.array([2*t-1,4*h-1,6*t*t-6*t+1,16*h*h-8*h+1,(2*t-1)*(4*h-1),
                     20*t**3-30*t*t+12*t-1])


def multinomial_check():
    for den in (3,4,7,13):
        for rate in [[.45,.22,.33],[.1,.05,.85],[.98,.02,0],[0,0,1],[0,1,0],[.65,.28,.07]]:
            outcomes=np.array([[a,b,den-a-b] for a in range(den+1) for b in range(den+1-a)])
            probs=multinomial(den,rate).pmf(outcomes)
            m,h,u=outcomes.T/den
            stats=np.stack(features(np.column_stack([1-u,m,h]),np.full(len(u),den)),axis=1)
            np.testing.assert_allclose(probs@stats,closed([1-rate[2],*rate[:2]]),atol=1.e-10)
    print('factorial moments agree across all enumerated outcomes')


def example():
    rng=np.random.default_rng(927162)
    g=np.repeat(np.arange(70000),6)
    a=rng.normal(size=(len(g),2))
    normal=.5+.15*np.tanh(a[:,0])+.15*rng.uniform(-1,1,len(g))
    response=.055*np.tanh(a[:,0])+.35*(normal-.5)+.10*(normal-.5)**2
    tr=normal+response
    assert tr.min()>0 and tr.max()<1
    fixed=np.column_stack([np.tanh(a[:,0]),a[:,1]])
    def data():
        y=rng.binomial(7,normal)/7
        t=rng.binomial(7,tr)/7
        m=np.stack([y,.7*y,.3*y],axis=1)
        q=features(m,np.full(len(g),7))
        return np.column_stack([fixed,q[0],q[2],t-y])
    f=data()
    m=data()
    cross=moment(f,m,g)
    same=moment(f,f,g)
    beta=lambda r:np.linalg.solve(r[:-1,:-1],r[:-1,-1])
    truth=np.array([.055,0,.175,.10/6])
    print('known effects',truth,'crossed',beta(cross),'reused',beta(same))
    np.testing.assert_allclose(beta(cross),truth,rtol=0,atol=.015)
    assert beta(same)[0]>2*truth[0]
    hand=np.zeros_like(cross)
    for j in range(100):
        x,y=f[6*j:6*(j+1)],m[6*j:6*(j+1)]
        for i in range(6):
            hand+=np.outer(x[i]-x.mean(0),y[i]-y.mean(0))/6
    np.testing.assert_allclose((hand+hand.T)/2,moment(f[:600],m[:600],g[:600]),atol=1e-12)


if __name__=='__main__':multinomial_check();example()
