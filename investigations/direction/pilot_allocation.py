# investigations/direction/pilot_allocation.py
"""Separate the frequency of discordant read pairs from their orientation."""
from pilot_support import *
from discordant import combine as mh
from scipy.optimize import minimize

TERMS=['intercept','A','B','TM','D1']
CONTRAST=['gain','loss']
CLASSES=['Astrong','both','opposed','TMstrong','shift']
COLUMNS_EST=['n','discordant_percent','fraction_favored_percent','gap_pp','mean_T','log2_odds','high_only','low_only']
COMP=['gap_change','frequency_component','orientation_component','delta_log2_odds',
      'delta_discordance','delta_favored','delta_mean_T']
BINS=['all','exactly_one_each']


def score(d):
    code=d['code']
    prof=strand_profiles(np.arange(4096))
    x=np.column_stack([np.ones(4096),prof[:,[0,1,2,6]]])
    assert np.linalg.matrix_rank(x)==len(TERMS)
    return x


def inference(X,p,q,check=False):
    # Every observation with both measurements can contribute up to one
    # discordance. This solves the weighted score equations for its sign.
    # For exactly one measurement per strand the data are integers.
    r=p+q
    use=r>0
    y=p[use];w=r[use];x=X[use]
    if w.sum()<35 or min(y.sum(),q.sum())<8 or np.linalg.matrix_rank(x)<len(TERMS):
        raise ValueError('insufficient discordance for regression')
    def calc(b):
        lin=x@b
        logl=np.dot(w,np.logaddexp(0,lin))-np.dot(y,lin)
        g=x.T@(w*sc.expit(lin)-y)
        return logl,g
    def curvature(b):
        t=sc.expit(x@b)
        return x.T@(x*(w*t*(1-t))[:,None])
    fit=minimize(calc,np.zeros(len(TERMS)),jac=True,hess=curvature,method='trust-exact',
                 options={'gtol':1.e-9,'maxiter':60})
    b=fit.x
    # Resolve round-off near the optimum by solving the score directly.
    for _ in range(4):
        if abs(calc(b)[1]).max()<1.e-8:break
        b=b-np.linalg.solve(curvature(b),calc(b)[1])
    if abs(calc(b)[1]).max()>=1.e-6 or abs(b).max()>=10 or np.linalg.cond(curvature(b))>1.e5:
        raise ValueError('weak or ill-conditioned sign estimate')
    if check:
        model=sm.GLM(np.column_stack([y,q[use]]),x,family=sm.families.Binomial()).fit()
        np.testing.assert_allclose(model.params,b,atol=1.e-7)
    return b/np.log(2)


def observation(ix,prob,depth,sign,code,chrom):
    side=(sign[ix]<0).astype('i4')
    h=prob[ix,side];l=prob[ix,1-side]
    n=depth[ix]
    assert n.min()>=1 and np.isfinite(h+l).all()
    p=h*(1-l)
    q=l*(1-h)
    if (n==1).all():assert np.isin(p+q,[0,1]).all()
    block=np.column_stack([np.ones(len(ix)),p,q,h+l,h-l,np.minimum(n[:,0],n[:,1]),n.sum(1)])
    by=np.vstack([np.bincount(chrom[ix]-1,weights=y,minlength=19) for y in block.T]).T
    join=np.column_stack([np.bincount((chrom[ix].astype('i8')-1)*4096+code[ix],weights=y,minlength=19*4096)
                          for y in block[:,:3].T]).reshape(19,4096,3)
    def jack(a):
        total=a.sum(axis=0,keepdims=True)
        return np.concatenate([total,total-a])
    agg=jack(by)
    X=jack(join)
    np.testing.assert_allclose(agg[:,:3],X.sum(1),atol=1.e-7)
    count,pos,neg,s,diff,*_=agg.T
    np.testing.assert_allclose(diff,pos-neg,atol=1.e-8)
    rate=pos+neg
    if count.min()<20 or np.minimum(pos,neg).min()<=0:
        raise ValueError('low support for a sign group')
    out=np.stack([count,100*rate/count,100*pos/rate,100*diff/count,50*s/count,np.log2(pos/neg),pos,neg],axis=1)
    return out,X


def at_site(raw,depth,ix,labels):
    # Arithmetic mean over measured reads on the same strand.
    a=depth[ix]
    t=raw[ix]
    assert np.isfinite(t).all() and a.min()>=1
    scale=t/100.
    p=scale[:,0]*(1-scale[:,1]);q=(1-scale[:,0])*scale[:,1]
    loc=(labels['chrom'][ix].astype('i8')-1)*4096+labels['code'][ix]
    h=np.column_stack([np.bincount(loc,weights=y,minlength=19*4096) for y in [p,q]]).reshape(19,4096,2)
    return np.concatenate([h.sum(0,keepdims=True),h.sum(0,keepdims=True)-h])


def ratio(a,b):
    # b is mutant, a control. D=f*o, f is discordance in percent and
    # o is 2*Pr(favored | discordant) − 1, on a -1 to +1 scale.
    ca=a[:,2]/50-1
    mb=b[:,2]/50-1
    freq=(b[:,1]-a[:,1])*(ca+mb)/2
    orient=(mb-ca)*(a[:,1]+b[:,1])/2
    gap=b[:,3]-a[:,3]
    np.testing.assert_allclose(freq+orient,gap,atol=1.e-8)
    return np.column_stack([gap,freq,orient,b[:,5]-a[:,5],b[:,1]-a[:,1],b[:,2]-a[:,2],b[:,4]-a[:,4]])


def group_row(d,inputs,name,spec,scr,X,features,log):
    ctrl,mut=inputs
    base=d['sets'][name,scr]
    store={};logit={}
    found=[]
    for k in [ctrl,mut]:
        raw=d['pilot'][:,k]
        n=raw[:,:,1]
        ok=base&(n.min(1)>0)
        if spec=='exactly_one_each':ok&=n.max(1)==1
        p=raw[:,:,0].astype(float)
        z=np.divide(p,n,out=np.full_like(p,np.nan),where=n>0)
        idx=np.flatnonzero(ok)
        tags=dict(coverage=spec,group=name,screen=scr,sample=ROSTER[k])
        sign_totals=at_site(z*100,n,idx,d)
        try:
            stat=np.stack([inference(X,h[:,0],h[:,1],check=(j==0)) for j,h in enumerate(sign_totals)])
        except ValueError as problem:
            log.append(dict(**tags,class_name='adjusted',error=str(problem)))
        else:
            logit[k]=stat
            found.append((tags,'log2_odds',stat,TERMS,len(idx),sign_totals[0].sum()))
        for seq,mask,direction in features:
            sub=np.flatnonzero(ok&mask)
            try:
                if not len(sub):raise ValueError('no observed sites')
                s,table=observation(sub,z,n,direction,d['shift' if seq=='shift' else 'code'],d['chrom'])
            except ValueError as problem:
                log.append(dict(**tags,class_name=seq,error=str(problem)))
                continue
            store[k,seq]=(s,table)
            found.append((tags,seq,s,COLUMNS_EST,len(sub),s[0,-2:].sum()))
    common=dict(group=name,coverage=spec,screen=scr,sample='mutant_minus_control')
    if len(logit)==2:found.append((common,'log2_odds',logit[mut]-logit[ctrl],TERMS,np.nan,np.nan))
    for seq in CLASSES:
        if (mut,seq) not in store or (ctrl,seq) not in store:continue
        a,first=store[ctrl,seq];b,second=store[mut,seq]
        delta=ratio(a,b)
        found.append((common,seq,delta,COMP,np.nan,np.nan))
        h=[mh(bm,ac,check=i==0) for i,(ac,bm) in enumerate(zip(first,second))]
        if any(v is None for v in h):
            log.append(dict(**common,class_name=seq,error='no informative exact 8-mer comparison on at least one omission'))
        else:
            found.append((common,seq,np.array(h),['eightmer','MH','n_motifs','matched_mass','product','effective_motifs'],np.nan,np.nan))
    return found


def main():
    d=data(fields=['code','shift','chrom','masks','pos'],stages=['pilot'])
    assert index('pilot')==ROSTER
    scores=score(d)
    features=[(a,b,c) for a,b,c,*_ in classes(d) if a in CLASSES]
    log=[];observed=[];packets=defaultdict(dict)
    for name in CONTRAST:
        for scr in ORDER:
            b=3-int(scr[1])
            for spec in BINS:
                results=group_row(d,PAIR[b],name,spec,scr,scores,features,log)
                for tags,k,arr,labels,n,mass in results:
                    for j,label in enumerate(labels):
                        observed.append(dict(**tags,class_name=k,term=label,observed=arr[0,j],n_sites=n,n_discordant=mass))
                        key=tags['sample'],tags['coverage'],tags['group'],k,label
                        packets[key][scr]=arr[:,j]
            print(name,scr,len(observed),len(log),flush=True)
    out=[]
    for (animal,spec,name,k,term),v in packets.items():
        meta=dict(sample=animal,coverage=spec,group=name,class_name=k,term=term)
        if animal=='mutant_minus_control':
            ids=['pair1','pair2','average'];keys=[['12','22'],['11','21'],ORDER]
        else:
            ids=['individual'];keys=[[a for a in ORDER if int(a[1])!=ADULT[ROSTER.index(animal)]]]
        for label,u in zip(ids,keys):
            if not all(j in v for j in u):continue
            signals=np.stack([v[j] for j in u])
            r=ranges(signals)
            out.append(dict(**meta,summary=label,**r))
    write(pd.DataFrame(log),TAB/'pilot_allocation_issues.tsv')
    write(pd.DataFrame(observed),TAB/'pilot_allocation_by_split.tsv.gz',float_format='%.12g')
    y=pd.DataFrame(out)
    write(y,TAB/'pilot_allocation.tsv.gz',float_format='%.12g')
    print(y.query("group=='gain' and sample=='mutant_minus_control' and summary=='average'").pivot(
        index=['coverage','class_name'],columns='term',values='value').round(3).to_string())


if __name__=='__main__':main()
