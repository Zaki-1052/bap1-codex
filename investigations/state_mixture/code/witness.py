# investigations/state_mixture/code/witness.py
"""Find actual pairs of normal mixtures admitted by distant direct-ratio comparisons."""
from distant import distant_panel
from paired_lp import markers,weighted_data
from model import *
from bounds import arithmetic_pseudovalues
from exchanges import start
from scipy.optimize import minimize


def evaluate(x,a,b):
    n = a.shape[1]
    c,m = x[:n],x[n:2*n]
    cm,mm,cn,mn = a@c,a@m,b@c,b@m
    assert min(cm.min(),mm.min(),cn.min(),mn.min())>0.
    ratios = np.log2(mm/mn)-np.log2(cm/cn)
    dc = b/cn[:,None]-a/cm[:,None]
    dm = a/mm[:,None]-b/mn[:,None]
    deriv = np.c_[dc,dm]/np.log(2.)
    return ratios,deriv


def ratio_table(p,y,keys,pairs):
    i,j = [np.array([keys.index(pair[k]) for pair in pairs]) for k in [0,1]]
    values = arithmetic_pseudovalues(y)
    return p[i],p[j],stat(values[i]-values[j],exact=False)


def optimize(a,b,d,se,baseline,include_control_prior):
    """Search for one feasible example. A local minimum never proves incompatibility."""
    n = a.shape[1]
    assert n==len(baseline)
    c0 = state_mask(STATES,GC)
    early = state_mask(STATES,'earlier')
    v = np.zeros(n)
    o = np.ones(n)
    if include_control_prior:
        extra = np.stack([np.r_[c0,v,0],np.r_[-early,v,0]])
        threshold = np.array([.70,-.02])
    else:
        extra = np.zeros((0,2*n+1))
        threshold = np.zeros(0)
    units = np.stack([np.r_[o,v,0],np.r_[v,o,0]])
    def fun(x):
        return x[-1],np.r_[v,v,1.]
    def limit(x):
        y,g = evaluate(x,a,b)
        u = (y-d)/se
        return np.r_[x[-1]+u,x[-1]-u,extra@x-threshold]
    def derivative(x):
        _,grad = evaluate(x,a,b)
        g = grad/se[:,None]
        k = np.ones(len(g))
        return np.r_[np.c_[g,k],np.c_[-g,k],extra]
    constraints = [dict(type='eq',fun=lambda x:units@x-1.,jac=lambda x:units),
                   dict(type='ineq',fun=limit,jac=derivative)]
    seed = np.r_[baseline,baseline,1.1*np.max(np.abs(d/se))]
    fit = minimize(fun,seed,method='SLSQP',jac=True,bounds=[(0.,1.)]*(2*n)+[(0.,None)],
                   constraints=constraints,options={'maxiter':500,'ftol':1.e-9})
    est = np.maximum(0,fit.x[:-1]).reshape(2,n)
    if np.max(abs(est.sum(1)-1.))>1.e-6:
        raise ArithmeticError('Invalid trial composition')
    est /= est.sum(1,keepdims=True)
    if include_control_prior:
        assert est[0,0]>=.70-1.e-7 and early@est[0]<=.02+1.e-7
    # Use an independent direct ratio to evaluate all constraints after numerical normalization.
    c,m = est
    expected_ratio = np.log2((a@m)*(b@c)/((a@c)*(b@m)))
    tmax = float(np.max(np.abs((expected_ratio-d)/se)))
    return fit,est,tmax


def main():
    trials,examples,predictions = [],[],[]
    for arm in ['F','M']:
        p,y,keys,additional = distant_panel(arm,STATES)
        spec = Spec(train=arm,reference=HELDOUT[arm])
        weighted,bulk,labels = weighted_data(spec,STATES)
        p,y,keys = np.vstack([p,weighted]),np.vstack([y,bulk]),keys+labels
        direct = PAIR_TARGETS[:3]
        tests = markers()+additional+direct+[('matched/'+a,'matched/'+b) for a,b in direct]
        aa,bb,obs = ratio_table(p,y,keys,tests)
        # Check the analytic derivatives at an interior trial.
        x = np.r_[np.linspace(1,2,len(STATES)),np.linspace(2,1,len(STATES))]
        x /= x[:len(STATES)].sum()
        _,coef = evaluate(x,aa,bb)
        num = []
        for row in np.eye(len(x)):
            num.append((evaluate(x+1.e-7*row,aa,bb)[0]-evaluate(x-1.e-7*row,aa,bb)[0])/2.e-7)
        np.testing.assert_allclose(coef,np.stack(num,axis=1),atol=2.e-6)
        state_share = class_index().groupby('state').anchor_signal.sum()
        profile = state_share.loc[STATES].to_numpy(float)
        profile[1:9]=0.
        profile /= profile.sum()
        starts = {'pure':start('pure'),'mixed':start('mixed'),'reference':profile,
                  'glia':np.r_[.7,np.zeros(8),np.full(10,.03)]}
        for n in [47,54]:
            crit = t.ppf(1.-.025/n,DF)
            for use_prior in [True,False]:
                results = []
                for name,baseline in starts.items():
                    meta = dict(train=arm,ref=spec.reference,n=n,prior=use_prior,initial=name,critical=crit)
                    fit,weights,score = optimize(aa[:n],bb[:n],obs['effect'][:n],obs['se'][:n],baseline,use_prior)
                    trials.append({**meta,'status':fit.status,'message':fit.message,'iterations':fit.nit,
                            'max_t':score,'admitted':score<=crit})
                    results.append((score,name,weights))
                score,name,w = min(results,key=lambda r:r[0])
                print(arm,n,use_prior,name,'largest t',round(score,4),'interval',round(crit,4),
                      'verified',score<=crit,flush=True)
                meta = dict(train=arm,ref=spec.reference,n=n,prior=use_prior,starting_point=name,
                        max_t=score,critical=crit,admitted=score<=crit)
                for k,cl in enumerate(STATES):
                    examples.append(dict(**meta,state=cl,ctrl=w[0,k],mut=w[1,k],difference=w[1,k]-w[0,k]))
                calc = expected(p,w[0],w[1])
                for j,(left,right) in enumerate(tests):
                    pr = calc[keys.index(left)]-calc[keys.index(right)]
                    obsval = obs['effect'][j]
                    se = obs['se'][j]
                    if j<n and score<=crit:
                        assert abs(pr-obsval)<=se*crit
                    predictions.append(dict(**meta,a=left,b=right,used=j<n,predicted=pr,
                                   measured=obsval,se=se,discrepancy=obsval-pr))
    write(pd.DataFrame(trials),'witness_trials.tsv')
    write(pd.DataFrame(examples),'witness_weights.tsv')
    write(pd.DataFrame(predictions),'witness_predictions.tsv')


if __name__=='__main__':
    main()
