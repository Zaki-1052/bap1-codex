# investigations/discordance/code/date_precision.py
"""Test the limits of early versus late information under a simple independent-error model."""
from regional_model import *
from itertools import combinations
import numpy as np
import pandas as pd
from scipy.linalg import lstsq

def scores(df,x,y):
    p=[k.shape[1] for k in x]
    assert len(p)==2 and min(p)>1
    # All columns residualized in the same observations, including intercept.
    z=np.column_stack([np.ones(len(df)),df.to_numpy(dtype=float)])
    v=np.column_stack(x+[y])
    assert np.isfinite(z).all() and np.isfinite(v).all()
    err=v-z@lstsq(z,v,lapack_driver='gelsy')[0]
    a,b=p
    A,B,Y=err[:,:a],err[:,a:a+b],err[:,a+b:]
    return A,B,Y

def comparisons(A,B,Y,chrom,outputs):
    def component(x):
        d=x.T@x/len(x)
        single=np.diag(d).mean()
        repeat=(d.sum()-np.trace(d))/(len(d)*(len(d)-1))
        avg=d.mean()
        return avg,repeat,repeat/single,repeat/avg
    results=[]
    av,re,e1,ef=component(A)
    bv,br,a1,af=component(B)
    Ay=A.mean(axis=1)
    By=B.mean(axis=1)
    for i,target in enumerate(outputs):
        y=Y[:,i]
        xy=np.mean(Ay*By)
        rhs=np.array([Ay@y,By@y])/len(y)
        var_y=y@y/len(y)
        for key,a,b in [('measured',av,bv),('adjusted',re,br)]:
            m=np.array([[a,xy],[xy,b]])
            valid=np.linalg.eigvalsh(m).min()>0
            fit=dict()
            if valid:
                beta=np.linalg.solve(m,rhs)
                r2=rhs@beta/var_y
                inc=np.array([r2-rhs[1]**2/b/var_y,r2-rhs[0]**2/a/var_y])
                valid=bool(r2<=1+1e-6)
                fit=dict(age_r=xy/np.sqrt(a*b),early_sd=beta[0]*np.sqrt(a),adult_sd=beta[1]*np.sqrt(b),
                         r2=r2,early_add=inc[0],adult_add=inc[1],extra_adult=inc[1]-inc[0])
            results.append(dict(target=target,method=key,n=len(y),early_rel_1=e1,adult_rel_1=a1,early_rel_mean=ef,adult_rel_mean=af,
                                valid=valid,early_var=a,adult_var=b,shared=xy,**fit))
    return pd.DataFrame(results)

def main():
    t=data()
    cols=['adult_T','adult_share','all_CAC_diff','all_CC_diff']
    model=features(t,'raw')[0]
    out=[]
    for mark,block in [('ub','histone_U'),('ac','acetylation')]:
        keys=[[k for k in t if k.startswith(age+'_'+mark+'_date')] for age in ['P12','adult']]
        assert [len(k) for k in keys]==[2,4 if mark=='ub' else 3]
        held=model['no_'+block]
        without=[k for k in held if k not in ['adult_'+mark+'_level','P12_'+mark+'_level']]
        nonmark=[k for k in without if not k.startswith(('P12_','adult_')) or k in ['adult_meanpc','adult_change']]
        for kind,pred in [('model',held),('omit_levels',without),('RNA_PC_sequence',nonmark)]:
            for scope in ['all','local']:
                z=prepare(t,scope,pred+sum(keys,[]),cols)
                xv=[z[v].to_numpy() for v in keys]
                a,b,y=scores(z[pred],xv,z[cols].to_numpy())
                for c in ['all']+AUTO:
                    use=z.chrom.ne(c).to_numpy()
                    d=comparisons(a[use],b[use],y[use],z.chrom[use],cols)
                    out.append(d.assign(mark=mark,adjustment=kind,scope=scope,omit=c))
                for i in range(b.shape[1]):
                    d=comparisons(a,np.delete(b,i,axis=1),y,z.chrom,cols)
                    out.append(d.assign(mark=mark,adjustment=kind,scope=scope,omit='date'+str(i)))
    full=pd.concat(out)
    write(full,TAB/'date_precision.tsv.gz')
    f=full.query("omit=='all' and method=='adjusted' and scope=='all' and target!='all_CC_diff'")
    print(f[['mark','adjustment','target','valid','early_rel_mean','adult_rel_mean','age_r','early_sd','adult_sd','early_add','adult_add']].round(4).to_string(index=False))
    print('nonpositive or incompatible fits',(~full.valid).sum(),'of',len(full))
    print(full.query("method=='adjusted' and adjustment=='model' and scope=='all' and omit!='all'").groupby(['mark','target']).extra_adult.agg(['min','max']))
if __name__=='__main__':main()
