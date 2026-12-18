# investigations/composition/code/missing.py
"""Sensitivity to absent profiles when the starting mixture is required to resemble the laboratory."""
from mixtures import *
from stress import omitted

def minimal_abs(x,y,slack,abs_tolerance,*,base_offset=5,genotype_offset=1,limit=None):
    # Variables are p_ctrl, p_mut, e_ctrl and e_mut (unknown contributions, one per panel),
    # the common chemistry offset, a common genotype offset and the maximum unrepresented fraction.
    # The unknown contribution can take any value between zero and 100 times its respective fraction.
    n,k=x.shape
    cols=2*k+2*n+3
    objective=np.zeros(cols);objective[-1]=1
    a=np.zeros((2*n,cols));a[:n,:k]=x;a[n:,k:2*k]=x
    a[:,2*k:2*k+2*n]=np.eye(2*n)
    a[:,-3]=1;a[n:,-2]=1
    frac=np.zeros((2,cols))
    frac[0,:k]=1;frac[1,k:2*k]=1
    bounds=[(0,1)]*(2*k)+[(0,100)]*(2*n)+[(-base_offset,base_offset),(-genotype_offset,genotype_offset),(0,1)]
    left=[];right=[]
    def add(Q,b):
        left.append(np.atleast_2d(Q));right.append(np.atleast_1d(b))
    # Sum in each group cannot exceed 1 and must be at least 1 less the optimum omitted pool size.
    add(frac,np.ones(2))
    deficit=-frac.copy();deficit[:,-1]=-1;add(deficit,-np.ones(2))
    hidden=np.repeat(frac,n,axis=0)*100
    hidden[:,2*k:2*k+2*n]=np.eye(2*n)
    add(hidden,np.full(2*n,100))
    if limit is not None:
        for j in [0,k]:
            v=np.zeros(cols);v[j]=-1
            add(v,-limit)
    if abs_tolerance is not None:
        observed=np.r_[y.control,y.mutant]
        add(a,observed+abs_tolerance)
        add(-a,abs_tolerance-observed)
    add(a[n:]-a[:n],y.hi.to_numpy()+slack)
    add(a[:n]-a[n:],slack-y.lo.to_numpy())
    left=np.vstack(left);right=np.concatenate(right)
    sol=linprog(objective,A_ub=left,b_ub=right,bounds=bounds,method="highs")
    if sol.status==2:return None
    assert sol.success and np.max(left@sol.x-right)<1e-6
    f=1-frac@sol.x
    assert abs(sol.fun-max(f))<1e-7
    pc=sol.x[:k];pm=sol.x[k:2*k]
    h=sol.x[2*k:2*k+2*n].reshape(2,n)
    v=(a@sol.x).reshape(2,n)
    aux=pd.DataFrame(dict(panel=y.index,ctrl_fit=v[0],mut_fit=v[1],ctrl_present=x@pc,mut_present=x@pm,
          ctrl_hidden=h[0],mut_hidden=h[1],ctrl_unseen_percent=h[0]/f[0] if f[0]>1e-7 else np.nan,
          mut_unseen_percent=h[1]/f[1] if f[1]>1.e-7 else np.nan))
    return dict(least_missing=sol.fun,offset=sol.x[-3],delta_offset=sol.x[-2],granule_ctrl=pc[0],granule_mut=pm[0],
             frac_ctrl=f[0],frac_mut=f[1]),aux

def main(mode):
    records=[];details=[]
    s=build_system(mode)
    for tag,sites in [('four',CORE),('all',ARMS)]:
        indices=s.z.index.get_indexer(sites)
        x=s.tx[indices];y=s.z.iloc[indices].copy()
        for marker_extra in [None,0.,1.,3.]:
            A=x;b=y;tol=np.zeros(len(y))
            if marker_extra is not None:
                A=np.vstack([x,s.mx]);b=pd.concat([y,s.y])
                tol=np.r_[tol,np.full(len(s.y),marker_extra)]
            simple=omitted(A,b.lo.values-tol,b.hi.values+tol,1)
            for e in [None,10,5,3,1]:
                for limit in [None,.70,.85]:
                    head=dict(sites=tag,marker_extra=marker_extra,level_tolerance=e,granule_floor=limit)
                    ans=minimal_abs(A,b,tol,e,limit=limit)
                    if ans is None:
                        records.append(dict(**head,feasible=False))
                        continue
                    m,z=ans
                    if limit is None and e is None:assert abs(m["least_missing"]-simple["required"])<1e-7
                    records.append(dict(**head,feasible=True,**m))
                    details.append(z.assign(**head))
    d=pd.DataFrame(records)
    write(d,TAB/f'unmeasured_limits_{mode}.tsv')
    write(pd.concat(details),TAB/f'unmeasured_profiles_{mode}.tsv.gz')
    print(d[(d.marker_extra==1)&(d.sites=='four')].round(4).to_string(index=False))
    print("feasible",d.feasible.sum(),len(d))
if __name__=="__main__":
    p=ArgumentParser()
    p.add_argument('--mode',choices=['sum','mod'],default='sum')
    main(p.parse_args().mode)
