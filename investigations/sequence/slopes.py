# investigations/sequence/slopes.py
"""Within-region regressions. Include one intercept per occupied region."""
import numpy as np
from preferences import LABELS

PN=len(LABELS)
MODELS={
    'common':['A','B','TM','D1','gc','extra_cg'],
    'joint':['A','B','TM','TH','D1','gc','extra_cg'],
    'formation':['A','B','E1','D1','gc','extra_cg'],
    'titration':['A','B','E1','E2','D1','gc','extra_cg'],
    'substrates':['A','B','TM','TH'],
}


def blocks(groups):
    """Require sorted integer group IDs. All locations in a group are contiguous."""
    assert np.all(np.diff(groups)>=0) and groups.size>0
    first=np.r_[0,np.flatnonzero(np.diff(groups))+1]
    n=np.diff(np.r_[first,len(groups)])
    return first,n


def demean(x,first,n):
    mean=np.add.reduceat(x,first,axis=0)/n[:,None]
    return x-np.repeat(mean,n,axis=0)


def matrix(x,y,g,equal=True):
    """Accumulate fixed-effect normal equations and matched-set means.

    The final row gives weights and sums, not an extra intercept in X'X.
    The crossproduct with outcomes needs centering of the predictors alone.
    """
    assert x.shape==(len(y),PN) and len(g)==len(x)
    first,n=blocks(g)
    center=demean(x,first,n)
    weight=np.repeat(1/n,n) if equal else np.ones(len(x))
    z=np.column_stack([center,np.ones(len(x))])*weight[:,None]
    a=z.T@x
    b=z.T@y
    out=np.empty((PN+1,PN+1+y.shape[1]))
    out[:,:PN]=a
    out[:,PN]=z.sum(axis=0)
    out[:,PN+1:]=b
    assert np.max(np.abs(out[:-1,PN]))<1e-6
    np.testing.assert_allclose(out[:PN,:PN],out[:PN,:PN].T,atol=1.e-7)
    assert np.isfinite(out).all()
    return out


def fit(mats,which=('common','joint','formation','titration','substrates'),allow_constant=()):
    """Solve for each full/omitted-chromosome matrix. Drop only known constant columns."""
    assert mats.shape[-2]==PN+1
    xx,xy=mats[...,:PN,:PN],mats[...,:PN,PN+1:]
    avg=mats[...,PN,PN+1:]/mats[...,PN,PN,None]
    assert np.all(mats[...,PN,PN]>0)
    yield 'level','mean',avg
    var=xx.diagonal(axis1=-2,axis2=-1)
    stable=var.reshape(-1,PN).min(0)>1.e-10
    for j,label in enumerate(LABELS):
        if not stable[j]:
            assert label in allow_constant and var[...,j].max()<1e-8,label
        else:yield 'marginal',label,xy[...,j,:]/var[...,j,None]
    for model in which:
        cols=[LABELS.index(t) for t in MODELS[model] if t not in allow_constant]
        sub=xx[...,cols,:][...,:,cols]
        if np.max(np.linalg.cond(sub))>=1e6:raise ValueError(('poor conditioning',model,np.linalg.cond(sub)))
        slope=np.linalg.solve(sub,xy[...,cols,:])
        for j,col in enumerate(cols):
            yield model,LABELS[col],slope[...,j,:]
        if model in ('joint','substrates','titration'):
            yield model,'both_TET',slope[...,2,:]+slope[...,3,:]


def verify(x,y,g):
    """Compute the same coefficients with a separate design including explicit intercepts."""
    import statsmodels.api as sm
    import pandas as pd
    first,n=blocks(g)
    assert len(first)>1
    for eq in (False,True):
        stat=matrix(x,y,g,eq)
        w=np.repeat(1/n,n) if eq else np.ones(len(x))
        fixed=pd.get_dummies(g,dtype=float).to_numpy()
        xx=np.column_stack([x[:,:PN],fixed])
        result={(key,k):v for key,k,v in fit(stat)}
        for key in MODELS:
            cols=[LABELS.index(q) for q in MODELS[key]]
            design=np.column_stack([xx[:,cols],fixed])
            for j in range(y.shape[1]):
                reg=sm.WLS(y[:,j],design,weights=w).fit()
                computed=np.array([result[(key,k)][j] for k in MODELS[key]])
                np.testing.assert_allclose(reg.params[:len(cols)],computed,atol=1.e-9,rtol=1.e-9)
        np.testing.assert_allclose(np.average(y,axis=0,weights=w),result['level','mean'])
    print('explicit fixed-intercept WLS verified',x.shape,y.shape,len(first),flush=True)
