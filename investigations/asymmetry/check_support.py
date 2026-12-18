# investigations/asymmetry/check_support.py
"""Diagnose weak overlap before interpreting the 12.5–50 kb H2AK119ub comparison."""
from balance import *
d=load('lineage',5)
for split in ['A','B']:
    comp={'A':'B','B':'A'}
    score=d['ub_'+split].values.astype(float)
    take=np.abs(score)>=np.quantile(abs(score),.8)
    y=score[take]>0
    sign=np.sign(score[take])
    for ctrl,other in [(None,[]),('A',[]),('A',[k for k in ANCHORS if k!='ub'])]:
        x=build(d[take],comp[split],ctrl,other)
        signal=x.to_numpy(float)
        signal/=signal.std(axis=0)
        for penalty in [.005,.00005,0.]:
            m=LogisticRegression(alpha=penalty,solver='newton-cholesky',max_iter=100,tol=1.e-10)
            m.fit(signal,y)
            p=m.predict_proba(signal)[:,1]
            w=np.where(y,1-p,p)
            w/=w.sum()
            gap=(sign*w)@signal
            print(split,ctrl,len(other),penalty,'ESS',1/(w@w),'largest weight',w.max(),'class errors',np.mean((p>=.5)!=y),
                  'intercept',sign@w,'residual',abs(gap).max(),x.columns[np.argmax(abs(gap))],flush=True)
