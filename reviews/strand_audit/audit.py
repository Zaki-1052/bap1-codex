# reviews/strand_audit/audit.py
"""Direct tests of enzyme specificity, coverage counts, and calculation checks."""
from models import np,pd,K,A,X,comp,features,load,save,report,design,fit,estimate

def signs():
    z=load()
    allrows=[]
    for group in ['gain','matched','loss']:
        for k in [1,2,3]:
            for relationship,flag in [('agree',X[:,0]*X[:,k]>1e-9),
                                      ('oppose',X[:,0]*X[:,k]<-1e-9),
                                      ('tie',np.abs(X[:,k])<=1e-9)]:
                flag=flag&(np.abs(X[:,0])>1e-9)
                if not flag.any():continue
                records=[]
                for b in (1,2):
                    d=z[f'{b}_{group}']
                    info=dict(pair=b,group=group,enzyme=features[k],orientation=relationship)
                    effects=[]
                    for g in ['c','m']:
                        t=d[g+'both']
                        mass=t[:,flag].sum(1)
                        alpha=(d[g+'bothdiff'][:,flag]@np.sign(X[flag,0]))
                        effects.append(100.*(alpha.sum()-np.r_[0,alpha])/(mass.sum()-np.r_[0,mass]))
                        info[g+'_mass']=mass.sum()
                        info[g+'_A']=np.average(np.abs(X[flag,0]),weights=t[:,flag].sum(0))
                        info[g+'_other']=np.average(np.abs(X[flag,k]),weights=t[:,flag].sum(0))
                        info[g+'_pp']=effects[-1][0]
                    delta=effects[1]-effects[0]
                    records.append(delta)
                    allrows.append(report(info,delta))
                allrows.append(report(dict(pair='mean',group=group,enzyme=features[k],orientation=relationship),
                                      np.mean(records,axis=0)))
    save('signs',allrows)

def verification():
    # Directly reconstruct every slope on one chromosome from observed dyads.
    chrom=A[0]
    with np.load(K/f'{chrom}.npz') as data:
        change=data['change']
        w=np.repeat(np.mean(change[:,:2]>=20,axis=1),data['n'])
        counts=data['counts'][:,:2].astype(float)
        z=X[data['code']]
    with np.load(K/f'{chrom}.agg.npz') as agg:
        stats=dict(zip(list(agg['columns']),agg['1_gain']))
    depth=counts.sum(3)
    rate=counts[:,:,:,0]/np.where(depth==0,1,depth)
    d=np.column_stack([np.ones(len(z)),z])
    both=(depth.min(2)>0)&(w[:,None]>0)
    diff=100*(rate[:,:,0]-rate[:,:,1])
    def ls(d,y,w):
        root=np.sqrt(w)
        return np.linalg.lstsq(d*root[:,None],y*root,rcond=None)[0]
    for j,prefix in enumerate(['c','m']):
        ok=both[:,j]
        ref=ls(d[ok],diff[ok,j],w[ok])[1:]
        val=fit(stats[prefix+'both'],stats[prefix+'bothdiff'],'joint')
        np.testing.assert_allclose(val,ref,atol=1e-10)
        print('Chr1',prefix,val,ref)
        # Explicit enumeration of cross-strand discordant read pairs.
        for i in np.where(ok)[0][::100]:
            pl,mi=[np.repeat([1,0],a.astype(int)) for a in counts[i,j]]
            np.testing.assert_allclose((pl[:,None]>mi).mean(),rate[i,j,0]*(1-rate[i,j,1]))
    same=(depth>0).all(1)&(depth[:,:,::-1]==0).all(1)&(w[:,None]>0)
    a,orient=np.nonzero(same)
    assert len(np.unique(a))==len(a) and not np.any(both[a])
    q=100*(rate[a,1,orient]-rate[a,0,orient])
    pred=ls(np.column_stack([d[a],d[a]*(1-2*orient)[:,None]]),q,w[a])
    val=fit(stats['plus'],stats['plusdiff'],'joint')-fit(stats['minus'],stats['minusdiff'],'joint')
    np.testing.assert_allclose(val,pred[-4:]*2,atol=1e-10)
    print('Chr1 shared single strand',val,pred[-4:]*2)
    # Known uniform logit shifts must produce zero change in strand log-odds.
    baseline=np.linspace(-3,3,len(X))
    beta=np.array([.10,.03,-.05,.20])
    for shift in [-1.,0.,1.]:
        p=1/(1+np.exp(-(baseline+shift+X@beta)))
        u=1/(1+np.exp(-(baseline+shift)))
        da=fit((p*(1-u)+u*(1-p)),p*(1-u),'joint',True)
        np.testing.assert_allclose(da,beta,atol=1e-8)
        print('uniform shift',shift,da)
if __name__=='__main__':
    verification()
    signs()
