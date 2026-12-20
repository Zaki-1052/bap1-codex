# investigations/gene_contacts/code/scale_joint.py
"""Bounds for two simultaneous contrasts of one measured DNA profile."""
import numpy as np
import pandas as pd
from scipy.optimize import linprog
from scale_change import materials,profile,bound
from inputs import save
from strength import interval

READOUTS=['H','F','T','S']
RANKINGS=['ac20','P21ratio']
STAGES={'P12':0,'adult':8}

def segments(x,w):
    """Both linear contrasts equal a sum of vectors multiplied by slopes in [0,1]."""
    assert w.shape==(len(x),2)
    np.testing.assert_allclose(w.sum(0),0,atol=1.e-9)
    ids=np.argsort(x)
    steps=np.diff(x[ids])
    # A constant offset cancels because each set of coefficients sums to zero.
    survival=-np.cumsum(w[ids],axis=0)[:-1]
    survival[np.abs(survival)<1e-12]=0
    a=steps[:,None]*survival
    np.testing.assert_allclose(a.sum(0),x@w,atol=1e-9)
    return a

def maximize(a,target):
    """Maximum second contrast when the first is fixed. Fractional knapsack."""
    b=a.copy()
    # Reflect negative segments so that moving along them increases coordinate 1.
    neg=b[:,0]<0
    start=b[neg].sum(0)
    b[neg]*=-1
    flat=b[:,0]==0
    base=start[1]+np.maximum(b[flat,1],0.).sum()
    u,v=b[~flat].T
    room=target-start[0]
    if room< -1.e-9 or room>u.sum()+1.e-9:
        return np.nan
    order=np.argsort(-v/u)
    used=np.r_[0,np.cumsum(u[order])[:-1]]
    step=np.minimum(1,np.maximum(0,(room-used)/u[order]))
    np.testing.assert_allclose(step@u[order]+start[0],target,atol=2.e-9)
    return base+step@v[order]

def solve(x,y,w,verify=False,method="highs"):
    a=segments(x,w)
    control=x@w
    target=y@w
    lo1,hi1=bound(x,w[:,0])
    lo,hi=bound(x,w[:,1])
    high=maximize(a,target[0])
    low=-maximize(a*np.array([1.,-1.]),target[0])
    ok=bool(lo1-1e-9<=target[0]<=hi1+1e-9)
    assert ok==bool(np.isfinite(high) and np.isfinite(low))
    if ok:
        assert lo-1.e-8<=low<=high+1.e-8 and high<=hi+1.e-8
        if verify:
            # Independent LP via HiGHS. Multiply objective and constraint to keep tiny
            # vector components away from solver feasibility thresholds.
            for sign,value in [(-1,high),(1,low)]:
                res=linprog(sign*1e6*a[:,1],A_eq=a[:,0][None,:]*1e6,b_eq=[target[0]*1e6],
                            bounds=(0.,1.),method=method,options={'presolve':False})
                assert res.success,res.message
                print(method,sign,'objective',res.fun*sign/1e6,'iterations',res.nit,flush=True)
                np.testing.assert_allclose(value,res.fun*sign/1e6,atol=3.e-6)
    return dict(c_between=control[0],m_between=target[0],c_within=control[1],m_within=target[1],
                base_low=lo1,base_high=hi1,low=lo,high=hi,between_feasible=ok,
                joint_low=low,joint_high=high,above=target[1]-high,below=low-target[1],
                joint_feasible=ok and low-1.e-8<=target[1]<=high+1.e-8,
                affine_prediction=target[0]/control[0]*control[1] if abs(control[0])>1e-10 else np.nan)

def weights(s,score,local):
    # Within gene only, optionally condition on the top group of genes.
    v=profile(s,score,False)
    a=v['between','contrast']
    b=v['within','contrast']
    if local=='top':
        b=b*(a>0)
        b/=b[b>0].sum()
    return np.column_stack([a,b])

def main(method="highs",prefix="scale_joint"):
    s,d,info=materials()
    assert s.cc.nunique()==19
    results=[];summary=[]
    for score in RANKINGS:
        for local in ['all','top']:
            for population in ['all','dense']:
                if population=='all':
                    t=s
                else:
                    t=s[s.n>=25]
                    t=t[t.groupby('gene').gene.transform('size')>=6]
                # Recreate both rankings after leaving out a chromosome.
                for omit in range(20):
                    if omit and population=='dense':
                        break
                    q=t[t.cc!=omit]
                    w=weights(q,score,local)
                    for label in READOUTS:
                        u=d[label][q.index]
                        for age,k in STAGES.items():
                            ids={'reference':score,'population':population,'local':local,'omitted':omit,
                                 'bins':len(q),'genes':q.gene.nunique(),'stage':age,'mark':label}
                            c,m=u[:,k:k+4],u[:,k+4:k+8]
                            sizes=range(5) if not omit and age=='adult' else [0]
                            for j in sizes:
                                # Young controls have no cross-genotype batch pairs.
                                x=c[:,j-1] if j else c.mean(1)
                                y=m[:,j-1] if j else m.mean(1)
                                verify=(omit==j==0 and age=='adult' and population=='all')
                                solution=solve(x,y,w,verify=verify,method=method)
                                results.append({**ids,'assignment':j,'lp':verify and solution['between_feasible'],**solution})
                    if omit==0:
                        print(score,local,population,len(q),'calculated',flush=True)
    table=pd.DataFrame(results)
    save(table,prefix+'.tsv.gz')
    parts=table.query("population=='all' and assignment==0")
    for key,q in parts.groupby(['reference','local','stage','mark']):
        assert q.omitted.tolist()==list(range(20))
        y=q.iloc[0]
        for name in ['above','below','affine_error','interaction','between','within']:
            if name in ('above','below') and not q.between_feasible.all():
                continue
            r={'between':q.m_between-q.c_between,'within':q.m_within-q.c_within,
               'interaction':q.m_within-q.c_within-q.m_between+q.c_between,
               'affine_error':q.m_within-q.affine_prediction,'above':q.above,'below':q.below}[name]
            summary.append([*key,name,*interval(r.to_numpy())])
    z=pd.DataFrame(summary,columns=['reference','local','stage','mark','quantity','value','lo','hi'])
    save(z,prefix+'_range.tsv')
    print(parts.query("omitted==0 and stage=='adult'").round(4).to_string(index=False))
    print(z.query("reference=='ac20' and stage=='adult' and quantity in ['above','below','affine_error']").round(4).to_string(index=False))
    print('LP-checked rows',int(table.lp.sum()))

if __name__=='__main__':
    main()
