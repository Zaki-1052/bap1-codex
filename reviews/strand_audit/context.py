# reviews/strand_audit/context.py
"""Post hoc cross-chromosome coverage controls and direct additive vs residual tests."""
from models import np,pd,load,prepare,save,report,full,comp,X

D=np.column_stack([np.ones(4096),X])
def bias(train):
    # For a word and its reverse complement, use both in opposite orientations.
    # One half-count on each side protects against complete absence.
    return np.log((train[0]+train[1,comp]+.5)/(train[1]+train[0,comp]+.5))

def stable_counts(dat):
    a=[]
    for g in ['c','m']:
        delta=dat[g+'asym']
        mass=dat[g+'strand']
        a.append(np.stack([(mass+delta)/2,(mass-delta)/2],axis=1))
    return np.stack(a,axis=1)

def fitted(x,w,y):
    return np.linalg.solve((x.T*w)@x,x.T@y)

def components(w,y):
    # Decompose A in the current support using the other enzyme scores and bases.
    # The fitted contribution of the other scores can be absorbed in nuisance terms.
    n=np.delete(D,1,axis=1)
    allvars=np.column_stack([n,full])
    beta=fitted(allvars,w,w*X[:,0])
    part=full@beta[-9:]
    residual=X[:,0]-allvars@beta
    np.testing.assert_allclose(allvars.T@(w*residual),0,atol=1e-7)
    z=np.column_stack([n,part,residual])
    a,r=fitted(z,w,y)[-2:]
    np.testing.assert_allclose(r,fitted(np.column_stack([D,full]),w,y)[1],atol=1e-9)
    uniform=np.linalg.lstsq(allvars,X[:,0],rcond=None)[0]
    fixed=np.column_stack([n,full@uniform[-9:],X[:,0]-allvars@uniform])
    u,v=fitted(fixed,w,y)[-2:]
    return np.array([a,r,a-r,fitted(D,w,y)[1],u,v,u-v])

def estimate(gain,train,kind,loo):
    use=np.arange(19)!=loo
    out=[]
    for ix,(w,y) in enumerate(prepare(gain,kind)):
        weights=w[use].sum(0)
        totals=y[use].sum(0)
        est=components(weights,totals)
        stats=[]
        for test in [0,1]:
            fold=(np.arange(19)%2==test)
            q=train[use&~fold].sum(0)
            basis=np.column_stack([bias(q.sum(0)),bias(q[0]),bias(q[1])])
            for spec,b in enumerate([basis[:,:1],basis[:,1:]]):
                z=np.column_stack([D,b])
                nz=z.shape[1]
                if len(stats)<=spec:stats.append(np.zeros((nz,nz+1)))
                stats[spec][:,:nz]+=(z.T*w[use&fold].sum(0))@z
                stats[spec][:,nz]+=z.T@y[use&fold].sum(0)
        coeff=[np.linalg.solve(row[:,:-1],row[:,-1])[1] for row in stats]
        out.append(100*np.r_[est,coeff])
    return (out[1]-out[0])*(-1 if kind=='single' else 1)

if __name__=='__main__':
    allsets=load()
    results=[]
    diag=[]
    for kind in ['both','single']:
        block=[]
        for batch in [1,2]:
            a=allsets[f'{batch}_gain']
            train=stable_counts(allsets[f'{batch}_stable'])
            if kind=='both':
                folds=np.arange(19)%2
                qs=[train[folds==j].sum(0) for j in [0,1]]
                for group,f in [('paired',lambda q:q.sum(0)),('control',lambda q:q[0]),('mutant',lambda q:q[1])]:
                    e,o=[bias(f(q)) for q in qs]
                    r=np.corrcoef(np.column_stack([X[:,0],e,o]).T)
                    diag.append(dict(pair=batch,scope=group,agreement=r[1,2],A_even=r[0,1],A_odd=r[0,2]))
            values=np.array([estimate(a,train,kind,j) for j in range(-1,19)])
            block.append(values)
        for batch,v in zip(['1','2','mean'],[*block,np.mean(block,axis=0)]):
            for i,metric in enumerate(['additive','residual','additive_minus_residual','joint','uniform_additive','uniform_residual','uniform_contrast','pooled_bias','both_bias']):
                results.append(report(dict(measure=kind,pair=batch,metric=metric),v[:,i]))
    save('context',results)
    save('bias_correlations',diag)
