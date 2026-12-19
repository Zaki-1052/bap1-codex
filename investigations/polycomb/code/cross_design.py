# investigations/polycomb/code/cross_design.py
"""Find four positive weight distributions that satisfy shared and pair-specific balance equations."""
from dataclasses import dataclass

import numpy as np
import pandas as pd
from scipy.optimize import minimize, least_squares
from scipy.special import expit, logit, logsumexp

class NoSupport(RuntimeError):
    """The requested common population has insufficient numerical or empirical support."""


@dataclass
class Balanced:
    weights: np.ndarray
    status: dict
    constraints: pd.DataFrame


def blocks(d,group,common,within_u,within_k):
    """Order is low U/low K, low U/high K, high U/low K, high U/high K."""
    assert set(np.unique(group))=={0,1,2,3}
    out=[];names=[]
    for features,pairs in [(common,[(0,1),(0,2),(0,3)]),
                          (within_u,[(0,1),(2,3)]),(within_k,[(0,2),(1,3)])]:
        if not features:
            continue
        z=d[features].to_numpy(dtype='f8')
        if not np.isfinite(z).all():
            raise ValueError('Nonfinite design variable')
        # A constant variable is already balanced.
        sigma=z.std(axis=0)
        selected=sigma>1e-11
        if not selected.any():
            continue
        standard=(z[:,selected]-z[:,selected].mean(axis=0))/sigma[selected]
        for first,second in pairs:
            direction=(group==second).astype(float)-(group==first).astype(float)
            out.append(standard*direction[:,None])
            names.extend([(first,second,x) for x in np.array(features)[selected]])
    return (np.column_stack(out) if out else np.empty((len(d),0))),names


def balance(d,group,common=(),within_u=(),within_k=(),min_ess=10.):
    """Maximize entropy within each arm. Report any unsupported comparison explicitly."""
    group=np.asarray(group)
    ids=[np.flatnonzero(group==j) for j in range(4)]
    if min(map(len,ids))<10:
        raise NoSupport('An arm contains fewer than ten observations')
    a,keys=blocks(d,group,common,within_u,within_k)
    initial=np.zeros(len(d))
    for ix in ids:
        initial[ix]=1/len(ix)
    w=initial.copy()
    diagnostics=dict(n_terms=a.shape[1],rank=0,iterations=0,converged=True,status=0,message='uniform')
    if a.shape[1]:
        # Precondition by the summed covariance within groups. At equal weights
        # this is the Hessian of the dual objective. Verify *all* original moments
        # afterwards, including any dependent equations omitted by the transform.
        h=np.zeros((a.shape[1],a.shape[1]))
        for ix in ids:
            q=a[ix]-a[ix].mean(axis=0)
            h+=q.T@q/len(ix)
        vals,vecs=np.linalg.eigh(h)
        use=vals>max(1e-10,vals.max()*1e-10)
        if not use.any():
            raise NoSupport('No within-arm variation in constraints')
        b=a@(vecs[:,use]/np.sqrt(vals[use]))
        pre=[b[ix] for ix in ids]
        def objective(t):
            value=0.
            slope=np.zeros(len(t))
            for u in pre:
                prediction=u@t
                total=logsumexp(prediction)
                value+=total-np.log(len(u))
                slope+=np.exp(prediction-total)@u
            return value,slope
        fit=minimize(objective,np.zeros(b.shape[1]),jac=True,method='BFGS',options={'gtol':2.e-9,'maxiter':150})
        if not np.isfinite(fit.fun) or np.max(np.abs(fit.x))>1.e4:
            raise NoSupport('Unbounded or nonfinite dual objective')
        # The dual objective can round to equal values before the constraints
        # reach machine precision. Refine directly on the same moment equations.
        def jacobian(t):
            h=np.zeros((len(t),len(t)))
            for u in pre:
                score=u@t
                prob=np.exp(score-logsumexp(score))
                centered=u-prob@u
                h+=centered.T@(centered*prob[:,None])
            return h
        result=least_squares(lambda z:objective(z)[1],fit.x,jac=jacobian,
                             xtol=1e-11,ftol=1e-12,gtol=1e-13,max_nfev=30)
        if not result.success or np.max(np.abs(result.fun))>1.e-8:
            raise NoSupport(f'Unsatisfied moment equations, {result.message}')
        diagnostics.update(rank=b.shape[1],iterations=fit.nit,converged=result.success,
                           status=result.status,message=str(result.message),dual_value=objective(result.x)[0],
                           bfgs_success=fit.success,bfgs_status=fit.status,bfgs_message=str(fit.message),
                           n_refine=result.nfev,final_gradient=np.max(np.abs(result.fun)))
        maximum_change=0.
        for ix,u in zip(ids,pre,strict=True):
            before=u@fit.x
            score=u@result.x
            w[ix]=np.exp(score-logsumexp(score))
            maximum_change=max(maximum_change,np.max(np.abs(w[ix]-np.exp(before-logsumexp(before)))))
        diagnostics['max_weight_change']=maximum_change
    if not np.isfinite(w).all() or w.min()<=0:
        raise NoSupport('Weights at numerical boundary')
    result=np.column_stack([w*(group==j) for j in range(4)])
    np.testing.assert_allclose(result.sum(axis=0),np.ones(4),atol=1e-8)
    ess=1/(result**2).sum(axis=0)
    err=w@a
    worst=np.max(np.abs(err),initial=0.)
    diagnostics.update(max_smd=worst,minimum_ess=ess.min(),maximum_weight=w.max())
    if worst>1e-6:
        raise NoSupport(f'Original balance residual {worst} after {diagnostics["iterations"]} iterations')
    if ess.min()<min_ess or w.max()>.35:
        raise NoSupport(f'Concentrated fit, minimum ESS {ess.min():.4f}, largest weight {w.max():.4f}')
    info=pd.DataFrame(keys,columns=['left','right','variable'])
    info['raw']=initial@a
    info['matched']=err
    return Balanced(result,diagnostics,info)


def direct_test(d,group):
    """For one binary covariate the entropy solution has a closed-form common log odds."""
    x=d['protein_body'].astype(float).to_numpy()
    fractions=np.array([x[group==j].mean() for j in range(4)])
    assert 0<fractions.min()<fractions.max()<1
    target=expit(logit(fractions).mean())
    probe=balance(d,group,common=['protein_body'])
    test=x@probe.weights
    np.testing.assert_allclose(test,np.full(4,target),atol=1.e-7)
    for j in range(4):
        for flag in [0,1]:
            use=(group==j)&(x==flag)
            expected=(target if flag else 1-target)/use.sum()
            np.testing.assert_allclose(probe.weights[use,j],expected,atol=1.e-8)
    print('binary entropy check',fractions,'target',target,'estimated',test,flush=True)
