# investigations/contacts/code/k36_balance.py
"""Simultaneously balance all four extreme groups by minimum-variance weights."""
from common import *
from k36_context import K0,KCTRL,K3,U0,UK,PC,CORE
from axes import SEQ
from scipy.linalg import eigh
from scipy.optimize import minimize
import pyarrow as pa
pa.set_cpu_count(1);pa.set_io_thread_count(1)
NAMES=['HH','HL','LH','LL']
COVARIATES=SEQ+CORE+[U0,'P12_ub_meanrank','adult_meanpc','P13_meanpc']
CHROMATIN=['adult_'+a+'_meanrank' for a in ['ac','atac','me3','ring','k36me3']]+[
           'P12_ac_meanrank','P12_me3_meanrank','cov_mean','cov_log','near_100_mean',
           'near_500_mean','P12_total_baseline','P12_fraction_baseline']
CHANGES=[PC,K3,'P13_change','P12_total_response','P12_fraction_response','cov_change','cov_logfold',
         'near_100_change','near_500_change']+['adult_'+a+'_response' for a in ['ac','atac','me3','ring','k36me3']]
OUTCOMES=['adult_total_response','adult_hmc_response','adult_mc_response','adult_fraction_response',
      'all_CAC_diff','far_CAC_diff','all_CC_diff','all_other_CA_diff','all_CTC_diff',
      'emseq_CAC','wgbs_CAC','wgc_delta_pool','P12_total_response','full_total',
      'adult_gst_response','all_CAC_base','all_CAC_mean','CAC_log','CAC_log5',
      'adult_total_baseline','adult_fraction_baseline','adult_total_batch1','adult_total_batch2',
      'adult_total_control1','adult_total_control2',UK,K0,KCTRL,PC,K3,U0,'cov_change','cov_mean']

def centered(x):
    v=np.asarray(x,dtype=float)
    return (v-v.mean(axis=0))/np.maximum(v.std(axis=0),1.e-9)

def constraints(q,labels,features,exp,state):
    # Each cell sums to one. Three orthogonal contrasts enforce equality of each
    # chosen moment. Also compare like ΔU in each U arm and like K in each K arm.
    group=np.eye(4)[labels]
    v=group@np.array([[1,1,1],[1,-1,-1],[-1,1,-1],[-1,-1,1]])
    y=centered(q[features])
    x=(y[:,:,None]*v[:,None,:]).reshape(len(q),-1)
    u=centered(q[exp])
    k=centered(q[state])
    adjust=[]
    for val,g in [(u,group@np.array([[1,0],[0,1],[-1,0],[0,-1]])),
                  (k,group@np.array([[1,0],[-1,0],[0,1],[0,-1]]))]:
        for z in [val,val**2]: adjust.append(z[:,None]*g)
    a=np.column_stack([group,x,*adjust])
    target=np.zeros(a.shape[1]); target[:4]=1.
    return a,target

def solve(a,b):
    # Primal min ||w||²/2 subject to A'w=b and w>=0. The positive part
    # gives the exact unconstrained dual gradient. Verify primal feasibility,
    # duality and nonnegativity explicitly before accepting a solution.
    g=a.T@a
    lam,basis=eigh(g)
    keep=lam>lam.max()*1.e-11
    if np.max(np.abs(b@basis[:,~keep]),initial=0.)>1.e-7: return None,'inconsistentConstraints',np.nan
    basis=basis[:,keep]/np.sqrt(lam[keep])
    f=a@basis
    c=b@basis
    def fun(l):
        w=np.maximum(f@l,0.)
        return .5*(w@w)-l@c, f.T@w-c
    fit=minimize(fun,c,method='L-BFGS-B',jac=True,options={'ftol':1.e-15,'gtol':1.e-11,'maxiter':400,'maxcor':25})
    coeff=basis@fit.x
    w=(a@coeff).clip(min=0.)
    dev=np.max(np.abs(a.T@w-b))
    gap=np.abs(w@w-coeff@b)
    if not np.all(np.isfinite(w)) or dev>1.e-5 or gap>1.e-6:
        return None,'insufficientOverlap',dev
    assert np.min(w)>=0. and gap<1.e-6
    return w,'ok',dev

def verified_solver():
    # Small independent constrained optimization on simulated covariates.
    rng=np.random.default_rng(917)
    n=240
    t=pd.DataFrame(rng.normal(size=(n,5)),columns=list('abcde'))
    key=np.arange(n)%4
    t.a+=.3*(key==2)
    a,b=constraints(t,key,['a','b','c'],'d','e')
    w,flag,dev=solve(a,b)
    assert flag=='ok'
    ref=minimize(lambda z:(.5*z@z,z),np.ones(n)*4./n,jac=True,
        method='SLSQP',constraints={'type':'eq','fun':lambda z:a.T@z-b,'jac':lambda z:a.T},
        bounds=[(0,None)]*n,options={'ftol':1.e-11})
    assert ref.success
    np.testing.assert_allclose(w,ref.x,atol=1.e-6)
    print('QP reference check',np.max(np.abs(w-ref.x)),dev)

def tables(d):
    chrom=pd.get_dummies(d.chrom,drop_first=True,dtype=float)
    d=pd.concat([d,chrom],axis=1)
    for suffix,c in [('','all_CAC_diff')]:
        for term,pseudo in [('CAC_log',0.),('CAC_log5',.5)]:
            den=d.all_CAC_base+pseudo
            num=den+d[c]
            d[term]=np.log2(num.where(num>0)/den.where(den>0))
    d.loc[d.full_n.lt(10),'full_total']=np.nan
    basic=COVARIATES+list(chrom.columns)
    sq=[U0,'adult_meanpc','P13_meanpc','P12_total_baseline','P12_fraction_baseline','cov_mean','adult_k36me3_meanrank',
        'adult_ac_meanrank','adult_me3_meanrank','log_nref','gc_frac']
    for k in sq: d[k+'_squared']=centered(d[k])**2
    history=basic+CHROMATIN
    now=history+CHANGES
    plus=now+[k+'_squared' for k in sq]
    rows=[];weights=[];summary=[];balance=[]
    for nq in [5,3]:
        for tag,exp,state in [('pooled',UK,K0),('control',UK,KCTRL)]:
            u=pd.qcut(d[exp],nq,labels=False)+1
            k=pd.qcut(d[state],nq,labels=False)+1
            ok=u.isin([1,nq])&k.isin([1,nq])
            lbl=(2*(k[ok]==1).astype(int)+(u[ok]==1).astype(int)).to_numpy()
            q=d.loc[ok]
            studies={'sequence':basic,'history':history,'changes':now,'extended':plus,
                     'batch1':plus+['adult_total_control2','adult_fraction_control2'],
                     'batch2':plus+['adult_total_control1','adult_fraction_control1']}
            for stage,cov in studies.items():
                a,b=constraints(q,lbl,cov,exp,state)
                w,status,dev=solve(a,b)
                key=[nq,tag,stage]
                print(key,status,'constraint error',dev)
                if w is None:
                    summary.append(key+[status,dev,0,0,0,0,0])
                    continue
                arm=w[:,None]*np.eye(4)[lbl]
                arm=arm/arm.sum(axis=0)
                eff=1/(arm**2).sum(axis=0)
                print('effective bins',eff.round(1),'max weight',round(arm.max(),5))
                summary.append(key+[status,dev,*eff,arm.max()])
                # Every arm has the same weighted mean, to numerical tolerance.
                z=centered(q[cov]); iz=arm.T@z
                assert np.max(np.ptp(iz,axis=0))<1.e-5
                for j,f in enumerate(cov):
                    before=[z[lbl==i,j].mean() for i in range(4)]
                    balance.append(key+[f,np.ptp(before),np.ptp(iz[:,j]),*iz[:,j]])
                weight=pd.DataFrame({'chrom':q.chrom,'start':q.start,'arm':np.array(NAMES)[lbl],
                                     'weight':arm.sum(axis=1),'n_quantiles':nq,'mark':tag,'balance':stage})
                weights.append(weight[weight.weight>0])
                y=q[OUTCOMES].to_numpy()
                good=np.isfinite(y)
                y=np.nan_to_num(y)
                bootstrap=np.random.default_rng(1054).multinomial(19,np.ones(19)/19,size=1500)
                means=[];support=[]
                ids=q.chrom.str[3:].astype(int).to_numpy()-1
                for i in range(4):
                    g=np.eye(19)[ids]*arm[:,i:i+1]
                    count=g.T@good
                    numerator=g.T@y
                    support.append(count.sum(axis=0))
                    resample=np.vstack([np.ones(19),bootstrap])
                    denom=resample@count
                    if not (denom>0).all(): raise ValueError('arm empty in chromosome bootstrap')
                    means.append((resample@numerator)/denom)
                delta=means[0]-means[1]-means[2]+means[3]
                for j,out in enumerate(OUTCOMES):
                    if stage.startswith('batch') and out.startswith('adult_total_batch') and not out.endswith(stage): continue
                    rows.append(key+[out,*[t[0,j] for t in means],delta[0,j],*np.quantile(delta[1:,j],[.025,.975]),
                                     min(s[j] for s in support)])
    head=['n_quantiles','mark','balance']
    tsv(pd.DataFrame(summary,columns=head+['status','max_error',*['ESS_'+k for k in NAMES],'max_weight']),
        'k36_balance_support.tsv')
    tsv(pd.DataFrame(balance,columns=head+['feature','range_before','range_after',*NAMES]),'k36_balance_checks.tsv.gz')
    tsv(pd.DataFrame(rows,columns=head+['outcome',*NAMES,'interaction','chrom_low','chrom_high','min_weight_kept']),
        'k36_balance_effects.tsv')
    pd.concat(weights,ignore_index=True).to_parquet(CACHE/'k36_balance.parquet',index=False,compression='zstd')

if __name__=='__main__':
    info();verified_solver()
    d=pd.read_parquet(CACHE/'context25.parquet',use_threads=False)
    tables(d)
