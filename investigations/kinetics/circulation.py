# investigations/kinetics/circulation.py
"""Relax the irreversible counterexample. Vary the unmeasured return flux, fitting only WT endpoints."""
import numpy as np
from scipy.linalg import expm
from scipy.integrate import solve_ivp
from scipy.optimize import least_squares,brentq
from common import read,write,Path,pd
import flows

OUT=Path(__file__).resolve().parent/'results'
SPEEDS=[0.,.025,.05,.1,.25,.5,1.,2.,4.]
NAMES=['at_least_20','ac_down','ac_up','k4_and_ring']
PHASES=['P12_ctrl','adult_ctrl','P12_mut','adult_mut']


def retrieve(d):
    g=d.set_index('stage').loc[PHASES]
    return np.stack([flows.states(r.mc,r.hmc,r.total,'typed') for r in g.itertuples()])


def evolve(p,e):
    return expm(e*p)


def generator(kind,a,b,c):
    rates=[a,b,c] if kind=='gain' else [c,a,b]
    gen=np.roll(np.eye(3),1,axis=0)-np.eye(3)
    return gen*np.array(rates)[None,:]


def solve(variables,kind,k):
    x,y,u,v=variables
    prior,why=flows.fit(x,y,kind)
    if prior is None:raise ValueError(why)
    def loss(logrates):
        a,b=np.exp(logrates)
        m=generator(kind,a,b,k)
        return (evolve(m,1.)@x-y)[1:]
    # The two-dimensional scenario is the starting point. Check another positive
    # increasing-rate initialization for numerical stability.
    fits=[]
    for add in (0.,k+1.):
        guess=np.array([prior.first+add,prior.second+add])
        opt=least_squares(loss,np.log(guess),bounds=(-13,7),gtol=1e-10,ftol=1e-12,xtol=1e-12,max_nfev=500)
        if opt.success and np.max(np.abs(opt.fun))<1.e-6:fits.append(np.exp(opt.x))
    if not fits:return dict(status='no feasible fit found')
    a,b=fits[0]
    m=generator(kind,a,b,k)
    check=solve_ivp(lambda t,z:m@z,[0.,1.],x,rtol=1e-11,atol=1e-12,method='DOP853')
    assert check.success
    np.testing.assert_allclose(check.y[:,-1],y,atol=2e-6,rtol=1e-7)
    assert len(fits)==1 or np.allclose(fits[0],fits[-1],rtol=1e-5,atol=1e-6)
    if k==0:
        np.testing.assert_allclose([a,b],[prior.first,prior.second],atol=1e-7)
        np.testing.assert_allclose(evolve(m,.74)@u,prior.predict(u,.74),atol=1.e-7)
    # Permit multiple crossings of the target total in [0,1]. A path that never
    # reaches the mutant amount is retained as a failed prediction of a lag.
    times=np.linspace(0.,1.,251)
    yhat=np.stack([evolve(m,t)@u for t in times])
    assert np.allclose(yhat.sum(axis=1),100) and yhat.min()>-1e-6
    miss=yhat[:,0]-v[0]
    edges=np.flatnonzero(miss[:-1]*miss[1:]<=0)
    out=dict(a=a,b=b,formation=m[1,0],first_oxidation=m[2,1],further_oxidation=m[0,2],initializations=len(fits),
             grid_hmax=float(yhat[:,2].max()),h_obs=v[2],roots=len(edges))
    if not len(edges):return dict(**out,status='no crossing between observed endpoints')
    roots=np.unique([brentq(lambda s:(evolve(m,s)@u)[0]-v[0],times[j],times[j+1]) for j in edges])
    h=np.array([(evolve(m,t)@u)[2] for t in roots])
    return dict(**out,status='fitted',t_min=roots.min(),t_max=roots.max(),h_min=h.min(),h_max=h.max(),
              h_miss_low=v[2]-h.max(),h_miss_high=v[2]-h.min())


def main():
    d=read(OUT/'endpoints.tsv')
    lines=[]
    for (kind,key),v in d.query("direction in ['gain','loss'] and selection in @NAMES").groupby(['direction','selection']):
        init=retrieve(v)
        for speed in SPEEDS:
            fit=solve(init,kind,speed)
            lines.append(dict(direction=kind,selection=key,unmeasured=speed,**fit))
        print(kind,key,len(lines),flush=True)
    t=pd.DataFrame(lines)
    write(t,OUT/'return_flow.tsv',float_format='%.11g')
    print(t.query("selection=='at_least_20'")[['direction','unmeasured','status','a','b','t_min','t_max','h_obs',
          'h_min','h_max','h_miss_low']].round(3).to_string(index=False))


if __name__=='__main__':main()
