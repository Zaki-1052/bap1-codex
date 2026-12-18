# investigations/kinetics/flows.py
"""Minimal consecutive first-order pathways. All times are fractions of an observed age interval.

This is a counterexample to unique mechanistic interpretation of cross-sectional
means. The model assumes well-mixed effective states and fixed rates, with one
transition set to zero. No rate is identified without those assumptions.
"""
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
from dataclasses import dataclass

ORDER={'loss':[1,2,0], 'gain':[0,1,2]} # loss M -> H -> U, gain U -> M -> H
MODES=['typed','unknown_to_m','unknown_to_h']
TIMES=[.74,1.]


def states(m,h,total,mode):
    """Alternative treatments of modified calls lacking a reliable type assignment."""
    if mode not in MODES:raise ValueError(mode)
    unknown=total-m-h
    assert np.min(unknown)>-2.e-5
    if mode=='unknown_to_h':h=total-m
    if mode=='unknown_to_m':m=total-h
    z=np.array([100.-m-h,m,h])
    if z.min() < -1.e-5:raise ValueError('Invalid state frequencies')
    return z


def profile(start,first,second,t):
    """Entries 0 and 1 transfer mass to the next state. The last is absorbing."""
    a=first*t;b=second*t
    # The divided difference tends to exp(-a) as b tends to a. Choose the
    # smaller exponent before evaluating the difference to avoid overflow.
    diff=np.abs(b-a)
    phi=np.ones_like(diff,dtype='f8')
    np.divide(-np.expm1(-diff),diff,out=phi,where=diff>0)
    x=start[0]*np.exp(-a)
    y=start[1]*np.exp(-b)+start[0]*a*np.exp(-np.minimum(a,b))*phi
    return np.array([x,y,np.sum(start)-x-y])


@dataclass
class Path:
    kind:str
    first:float
    second:float

    def predict(self,start,t):
        """Input and output are always (U,M,H) in percentage points."""
        seq=ORDER[self.kind]
        return profile(start[seq],self.first,self.second,t)[np.argsort(seq)]

    def matrix_check(self,start,t):
        # Integrate the column generator independently. See validate.py for a numerical caveat.
        a,b=self.first,self.second
        seq=ORDER[self.kind]
        matrix=np.array([[-a,0,0],[a,-b,0],[0,b,0]],float)
        if t>0:
            sol=solve_ivp(lambda s,y:matrix@y,[0.,float(t)],start[seq],rtol=1e-11,atol=1e-13,method="DOP853")
            if not sol.success:raise RuntimeError(sol.message)
            v=sol.y[:,-1]
        else:
            assert t==0
            v=start[seq]
        z=self.predict(start,t)
        np.testing.assert_allclose(v,z[seq],atol=2e-8,rtol=1e-8)
        assert np.isclose(z.sum(),100.) and z.min()>-1e-7 and z.max()<100.0000001

    def time_at_total(self,start,adult):
        # Only the total is supplied. The predicted split between M and H
        # uses no information from the adult genotype's relative composition.
        if not 0<adult<100:raise ValueError(adult)
        if self.kind=='gain':
            v=100.-adult
            if v>start[0] or self.first<=0:return np.nan
            return np.log(start[0]/v)/self.first
        f=lambda t: profile(start[ORDER[self.kind]],self.first,self.second,t)[2]-(100.-adult)
        if f(0)>1e-8:return np.nan
        if abs(f(0))<1e-8:return 0.
        if f(1000.)<0:return np.nan
        return brentq(f,0.,1000.,xtol=1.e-12)


def fit(control_start,control_end,kind):
    """Fit to control endpoints only. Missing and impossible paths are reported explicitly."""
    if kind not in ORDER:raise ValueError(kind)
    x=control_start[ORDER[kind]]
    y=control_end[ORDER[kind]]
    for v in (x,y):
        if not np.isfinite(v).all() or not np.isclose(v.sum(),100.):raise ValueError(v)
        if np.min(v)<=0:return None,'boundary composition'
    if x[0]<=y[0]:return None,'first species fails to decline'
    if x[2]>=y[2]:return None,'last species fails to increase'
    a=np.log(x[0]/y[0])
    score=lambda b: float(profile(x,a,b,1.)[1]-y[1])
    if score(1.e4)>0:return None,'second rate out of range'
    b=brentq(score,0.,1.e4,xtol=1.e-11)
    model=Path(kind,a,b)
    np.testing.assert_allclose(model.predict(control_start,1.),control_end,atol=1.e-7)
    return model,'fitted'


def compare(cs,ce,ms,me,kind,check=False):
    """Control start, control end, mutant start and mutant end. Compare independent predictions."""
    t0,t1,u0,u1=[100.-v[0] for v in [cs,ce,ms,me]]
    if abs(t1-t0)<.05:return {'status':'no sizeable control span'}
    f=(u1-u0)/(t1-t0)
    linear_h=ms[2]+f*(ce[2]-cs[2])
    frac_h=(ms[2]/u0+f*(ce[2]/t1-cs[2]/t0))*u1
    model,status=fit(cs,ce,kind)
    out=dict(status=status,progress_linear=f,h_linear=linear_h,h_share=frac_h,h_obs=me[2],
             h_resid_linear=me[2]-linear_h,h_resid_share=me[2]-frac_h,total_obs=u1,total_start=u0,
             total_normal=t1-t0,total_mutant=u1-u0,h_normal=ce[2]-cs[2],h_mutant=me[2]-ms[2],
             h_control=ce[2],m_control=ce[1],m_obs=me[1],h_initial=ms[2])
    if model is None:return out
    out.update(first=model.first,second=model.second)
    t=model.time_at_total(ms,u1)
    out['progress']=t
    if np.isfinite(t):
        pred=model.predict(ms,t)
        if not np.isclose(pred[1]+pred[2],u1,atol=1e-7):raise ValueError('total mismatch')
        out.update(h_pred=pred[2],h_error=me[2]-pred[2],m_pred=pred[1],m_error=me[1]-pred[1],
                   within=bool(t<=1.0))
        if check:model.matrix_check(ms,t)
    else:
        out['status']='mutant total unreached'
    if kind=='loss':
        # A coarse maximum is only for visualization, not fit to data.
        y=model.predict(ms,np.arange(1001,dtype=float)/1000.)
        peak=int(np.argmax(y[2]))
        out.update(h_max01=y[2,peak],peak_time=peak/1000.)
    for alpha in TIMES:
        p=model.predict(ms,alpha)
        if check:model.matrix_check(ms,alpha)
        name='at'+str(int(alpha*100))
        out.update({f'{name}_h':p[2],f'{name}_m':p[1],f'{name}_sum':100.-p[0],
                    f'{name}_sum_err':p[0]-me[0],f'{name}_h_err':me[2]-p[2]})
    return out


def test():
    checks=0
    for kind in ORDER:
        for a,b in [(0.01,.07),(.3,2.),(1.,1.),(.99999999,1.),(3.,.02),(5.,3.)]:
            p=Path(kind,a,b)
            x=np.array([38.,50.,12.])
            y=p.predict(x,1.)
            q,flag=fit(x,y,kind)
            assert flag=='fitted'
            np.testing.assert_allclose([a,b],[q.first,q.second],rtol=1e-7)
            for t in [0.,.001,.74,1.,1.6,5.]:
                q.matrix_check(x,t)
                if np.min(p.predict(x,t))>1.e-6:
                    np.testing.assert_allclose(q.time_at_total(x,100.-p.predict(x,t)[0]),t,atol=2.e-6)
                checks+=1
    assert fit(x,x,'gain')[0] is None and fit(x,x,'loss')[0] is None
    print(checks,'matrix checks with known rates and unidentifiable no-change case passed')


if __name__=='__main__':test()
