# investigations/architecture/code/statistics3d.py
"""Library and spatial sensitivity calculations for linear contrasts."""
from common import *
import itertools
from scipy.stats import t as tdist, rankdata

CON={'controlAge':np.array([-1,0,1,0]),'mutAge':np.array([0,-1,0,1]),'P13':np.array([-1,1,0,0]),
     'adult':np.array([0,0,-1,1]),'interaction':np.array([1,-1,-1,1]),'mean_age':np.array([-.5,-.5,.5,.5])}
# group order = P13 control, P13 mutant, adult control, adult mutant
def effects(y):
    shape=y.shape
    assert shape[-1]==12
    avg=y.reshape(*shape[:-1],4,3).mean(axis=-1)
    return {k:avg@c for k,c in CON.items()}
def welch(groups,c):
    c=np.asarray(c)
    assert len(groups)==len(c)
    n=np.array([len(v) for v in groups])
    s=np.array([v.var(ddof=1) for v in groups])
    m=np.array([v.mean() for v in groups])
    a=c*c*s/n
    est=c@m
    se=a.sum()**.5
    df=a.sum()**2/(a**2/(n-1)).sum()
    half=se*tdist.ppf(.975,df)
    low=sum(b*(v.min() if b>0 else v.max()) for b,v in zip(c,groups))
    high=sum(b*(v.max() if b>0 else v.min()) for b,v in zip(c,groups))
    return dict(estimate=est,se=se,lo=est-half,hi=est+half,df=df,rep_min=low,rep_max=high)
PA=np.array([[(2*(i in ix)-1)/3 for i in range(6)] for ix in itertools.combinations(range(6),3)])
def exact(x,k):
    # interaction randomization tests the sharp null of no genotype effect
    if k not in ('P13','adult','interaction'):return None
    p,q=PA@x[:6],PA@x[6:]
    vals={'P13':p,'adult':q,'interaction':q[:,None]-p[None,:]}[k]
    return np.mean(np.abs(vals)>=abs(vals.ravel()[0])-1e-11)
def z(x):
    assert np.isfinite(x).all()
    return (x-x.mean(axis=0))/x.std(axis=0)
def residual(x,Z):
    if Z is None:return x-x.mean(axis=0)
    Z=np.column_stack([np.ones(len(Z)),Z])
    return x-Z@np.linalg.lstsq(Z,x,rcond=None)[0]
def rho(x,y):
    return np.mean(z(rankdata(x))*z(rankdata(y)))
def slope(x,y):
    x=x-x.mean()
    return x@y/(x@x)
def chromstats(chrom,x,Y):
    """Resample chromosomes for spatial variability conditional on observed library means."""
    g,code=np.unique(chrom,return_inverse=True)
    n=len(g)
    draws=np.random.default_rng(735).multinomial(n,np.repeat(1/n,n),4000)
    mat=lambda x:np.stack([x[code==i].sum(axis=0) for i in range(n)])
    S=mat(np.ones(len(x)))
    A=mat(x);B=mat(Y)
    C=mat(x[:,None]*Y);D=mat(x*x)
    def compute(w):
        m=(w@A)/(w@S)
        return (w@C-m[:,None]*(w@B))/(w@D-m*(w@A))[:,None]
    loo=compute(1-np.eye(n))
    low,high=np.percentile(compute(draws),[2.5,97.5],axis=0)
    return pd.DataFrame({'chr_lo':low,'chr_hi':high,'leave_chr_min':loo.min(0),'leave_chr_max':loo.max(0)})
def projections(x,y,chrom,Z=None,boot=False):
    """OLS reference coefficient in each independent lab sample."""
    x=residual(x,Z)
    y=residual(y,Z)
    proj=slope(x,y)
    eff=effects(y)
    q=y.reshape(len(y),4,3)
    var=q.var(axis=2,ddof=1).mean(axis=0)/3
    out=[]
    for k,c in CON.items():
        row=welch(np.split(proj,4),c)
        delta=eff[k]
        assert np.isclose(row['estimate'],slope(x,delta))
        power=delta.var()-var@(c*c)
        row.update(contrast=k,n=len(y),perm=exact(proj,k),pearson=np.mean(z(x)*z(delta)),
                   spearman=rho(x,delta),x_sd=x.std(),y_sd=delta.std(),effect_per_sd=row['estimate']*x.std(),
                   variance_minus_noise=power)
        out.append(row)
    df=pd.DataFrame(out)
    if boot:df=pd.concat([df,chromstats(chrom,x,np.column_stack(list(eff.values())))],axis=1)
    return df,proj
