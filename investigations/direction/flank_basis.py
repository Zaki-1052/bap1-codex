# investigations/direction/flank_basis.py
"""Is the strand difference associated with a few bases or the more detailed profile?

Use a single sequence basis across assays, following the independent
review's 4,096-word sensitivity. Slopes per single-strand SD allow direct
comparison with the primary estimates. Ordinary effects include all
observations. Conditional effects are for discordant draws only.
"""
from pilot_all import *
from summarize import ranges
from scipy.special import expit
from same_sites import measure
import statsmodels.api as sm

BASIS_LABELS=['offset','A','B','TM','D1','additive','residual','additive_minus_residual','A_after_bases']
FREQUENCIES=['points','log2']
TYPES=['WGBS','TAB','Li39','pilot','nano_T','nano_H','nano_M']
SUPPORT=['standard','deep']
CONTROLS=['control','perturbed','difference']


def basis():
    words,comp,_,_=pref.load()
    raw=strand_profiles(np.arange(4096))[:,[0,1,2,6]]
    # A value for the last three bases is implicit in the reverse-complement
    # indicator at a mirrored position. Within an orientation contrast there
    # are three independent nucleotide contrasts at each of three positions.
    bases=np.array([list(w[:3]) for w in words])
    traits=(bases[:,:,None]==np.array(list('ACG'))).reshape(4096,9).astype(float)
    delta=traits-traits[comp]
    original=np.column_stack([np.ones(4096),raw])
    nuisance=original[:,[0,2,3,4]]
    model=np.column_stack([nuisance,delta])
    assert np.linalg.matrix_rank(model)==model.shape[1]
    beta=np.linalg.lstsq(model,raw[:,0],rcond=None)[0]
    additive=delta@beta[-9:]
    residual=raw[:,0]-model@beta
    np.testing.assert_allclose(model.T@residual,0.,atol=1.e-9)
    np.testing.assert_allclose(raw[:,0],nuisance@beta[:4]+additive+residual,atol=1.e-11)
    detailed=np.column_stack([nuisance,additive,residual])
    control=np.column_stack([original,delta])
    assert np.linalg.matrix_rank(control)==control.shape[1]
    design=dict(original=original,partition=detailed,bases=control)
    for t in design.values():np.testing.assert_allclose(t[comp,1:],-t[:,1:],atol=1.e-10)
    return design


def experiment(d,label):
    if label.startswith('nano'):
        y,n=ont(d)
        v=y[...,0]/100. if label=='nano_T' else y[...,1]/100.
        if label=='nano_M':v=(y[...,0]-y[...,1])/100.
        assert np.nanmin(v)>-1e-10 and np.nanmax(v)<1+1.e-10
        return np.clip(v,0.,1.),n,d['nano_main']
    measured,eligible=measure(d,label)
    y,n=measured.reshape(-1,4,2,2).transpose(3,0,1,2)
    return y,n,eligible


def accumulate(code,p,chrom=None):
    assert np.min(p)>=0. and np.max(p)<=1. and np.isfinite(p).all()
    c=code.astype('i8')
    size=4096
    if chrom is not None:
        c=c+4096*(chrom.astype('i8')-1)
        size*=19
    a,b=p.T
    forward=a*(1-b)
    opposite=b*(1-a)
    out=np.column_stack([np.bincount(c,minlength=size),
         *[np.bincount(c,weights=v,minlength=size) for v in [forward,opposite]]])
    assert out[:,0].sum()==len(code) and np.all(out[:,0]+1e-8>=out[:,1]+out[:,2])
    np.testing.assert_allclose(out[:,1].sum()-out[:,2].sum(),(a-b).sum(),atol=1.e-7)
    return out.reshape(-1,4096,3) if chrom is not None else out


def logistic(x,success,mass,test=False):
    # Independent log odds fits for the full data and chromosome omissions.
    # The design is fixed. Empty cells have zero mass and zero score.
    if np.min(mass.sum(1))<30 or np.linalg.matrix_rank(x)<x.shape[1]:
        raise ValueError('insufficient discordance')
    beta=np.zeros((len(mass),x.shape[1]))
    for step in range(40):
        p=expit(beta@x.T)
        score=(success-p*mass)@x
        if np.max(np.abs(score))<1.e-7:break
        weight=mass*p*(1-p)
        info=np.einsum('ki,ij,il->kjl',weight,x,x,optimize=True)
        if np.linalg.cond(info).max()>1.e6:raise ValueError('ill conditioned')
        beta+=np.linalg.solve(info,score[:,:,None])[:,:,0]
    else:raise ArithmeticError('no convergence')
    if np.max(abs(beta))>10:raise ValueError('unbounded model')
    if test:
        valid=mass[0]>0
        obs=np.column_stack([success[0],mass[0]-success[0]])
        fit=sm.GLM(obs[valid],x[valid],family=sm.families.Binomial()).fit()
        assert fit.converged
        np.testing.assert_allclose(beta[0],fit.params,atol=1e-6)
    return beta/np.log(2.)


def coefficients(hist,design,verify=False,odds=True):
    total=hist.sum(0,keepdims=True)
    counts=np.concatenate([total,total-hist])
    n,f,r=np.moveaxis(counts,-1,0)
    mass=f+r
    raw=[]
    for name,x in design.items():
        xx=np.einsum('ki,ij,il->kjl',n,x,x,optimize=True)
        xy=(f-r)@x
        if np.linalg.cond(xx).max()>1.e5:raise ValueError('ill conditioned standard model')
        b=100*np.linalg.solve(xx,xy[:,:,None])[:,:,0]
        if verify:
            take=n[0]>0
            test=sm.WLS(100*(f[0,take]-r[0,take])/n[0,take],x[take],weights=n[0,take]).fit()
            np.testing.assert_allclose(test.params,b[0],atol=1.e-7)
        res=np.stack([b,logistic(x,f,mass,test=verify)]) if odds else b[None]
        if name=='original':raw.append(res)
        if name=='partition':
            raw.append(res[:,:,-2:])
            raw.append((res[:,:,-2]-res[:,:,-1])[:,:,None])
        if name=='bases':raw.append(res[:,:,1:2])
    output=np.concatenate(raw,axis=2)
    assert output.shape[2]==len(BASIS_LABELS)
    assert np.isfinite(output).all()
    return output


def describe(label,split):
    # A pilot control from adult batch 1 uses the batch-2 screening label.
    # In the other studies both replicates are eligible for every split.
    if label=='pilot':
        pair=3-int(split[1])
        j=pair-1
        return [([j],ROSTER[j]),([2+j],ROSTER[3-j])]
    if label.startswith('nano'):return [([k],'CBM'+str(k+2)) for k in [0,1]]
    return [([j],str(j+1)) for j in range(4)]


def evaluate(hists,design,check):
    obs={}
    for name,h in hists.items():
        b=coefficients(h,design,verify=check)
        obs[name]=b
    return obs


def screen(stage,d,design,archive,source,support,omissions):
    y,n,eligible=experiment(d,stage)
    assert y.shape==n.shape and np.array_equal(np.isfinite(y),n>0)
    depths=['standard'] if stage=='pilot' or stage.startswith('nano') else SUPPORT
    for coverage in depths:
        limit=1 if coverage=='standard' else 3
        joint=eligible&(n.min((1,2))>=limit)
        for group in ['gain','loss']:
            results=defaultdict(dict)
            for split in ORDER:
                hists={}
                for ix,name in describe(stage,split):
                    k=ix[0]
                    ok=d['sets'][group,split]&(joint if stage!='pilot' else n[:,k].min(1)>=1)
                    loc=np.flatnonzero(ok)
                    frame=accumulate(d['code'][loc],y[loc,k],d['chrom'][loc])
                    hists[name]=frame
                    h=frame.sum((0,1))
                    support.append(dict(dataset=stage,depth=coverage,group=group,split=split,sample=name,sites=len(loc),
                                  discordant=h[1]+h[2],mean_t=100.*y[loc,k].mean(),
                                  strand_depth=n[loc,k].mean(),min_chr_omission=int(len(loc)-frame[:,:,0].sum(1).max())))
                try:
                    obs=evaluate(hists,design,(group=='gain' and split=='11' and coverage=='standard'))
                except ValueError as err:
                    omissions.append(dict(dataset=stage,depth=coverage,group=group,split=split,reason=str(err)))
                    continue
                for name,b in obs.items():
                    rows=b[:,0,:].ravel()
                    source.append(dict(dataset=stage,depth=coverage,group=group,split=split,sample=name,
                          **dict(zip([m+'_'+k for m in FREQUENCIES for k in BASIS_LABELS],rows))))
                a=np.stack(list(obs.values()))
                if stage.startswith('nano'):
                    stats={'average':a.mean(0)}
                else:
                    p,q=np.split(a,2)
                    stats={'control':p.mean(0),'perturbed':q.mean(0),'difference':(q-p).mean(0)}
                    if stage!='pilot':
                        stats.update({'pair1':q[0]-p[0],'pair2':q[1]-p[1]})
                for k,v in stats.items():results[k][split]=v
            for outcome,test in results.items():
                if len(test)!=4:continue
                arr=np.stack([test[s] for s in ORDER])
                archive[stage,coverage,group,outcome]=arr
                if stage=='pilot' and outcome=='difference':
                    archive[stage,coverage,group,'pair1']=arr[[1,3]]
                    archive[stage,coverage,group,'pair2']=arr[[0,2]]
        print(stage,coverage,len(source),len(omissions),flush=True)


def summarize(records,prefix):
    allrows=[];blocks=[]
    for info,v in list(records.items()):
        stage,spec,group,label=info
        if group=='gain' and (stage,spec,'loss',label) in records:
            records[stage,spec,'gain_minus_loss',label]=v-records[stage,spec,'loss',label]
    for (stage,spec,group,label),v in sorted(records.items()):
        # assignment, estimator, chromosome, term
        st=ranges(v.transpose(0,2,1,3))
        for j,method in enumerate(FREQUENCIES[:v.shape[1]]):
            for i,term in enumerate(BASIS_LABELS):
                allrows.append(dict(dataset=stage,depth=spec,group=group,effect=label,method=method,term=term,
                                   index=len(blocks),**{k:q[j,i] for k,q in st.items()}))
                blocks.append(v[:,j,:,i].mean(0))
    result=pd.DataFrame(allrows)
    write(result,TAB/f'{prefix}.tsv.gz',float_format='%.12g')
    store(TAB/f'{prefix}_jackknife.npz',dict(effects=np.stack(blocks)))
    show=result.query("method=='points' and depth=='standard' and term in ['A','TM','additive','residual','A_after_bases']")
    print(show.pivot(index=['dataset','group','effect'],columns='term',values='value').round(3).to_string())


def test():
    design=basis()
    base=design['partition']
    n=100000
    rng=np.random.default_rng(140288)
    code=rng.integers(0,4096,n)
    delta=.07*base[:,4]-.025*base[:,5]
    p=np.column_stack([.5+delta[code]/2,.5-delta[code]/2])
    h=accumulate(code,p,rng.integers(1,20,n))
    b=coefficients(h,design,verify=True)
    np.testing.assert_allclose(b[0,:,5:7],np.tile([7,-2.5],(20,1)),atol=1.e-8)
    # The log odds of discordant draws equals the difference of logit levels.
    p=np.column_stack([expit(.8+delta[code]),expit(np.full(n,.8))])
    b=coefficients(accumulate(code,p,rng.integers(1,20,n)),design,verify=True)
    np.testing.assert_allclose(b[1,:,5:7]*np.log(2.),np.tile([.07,-.025],(20,1)),atol=1.e-8)
    assert np.max(abs(design['partition'][:,4:6].mean(0)))<1.e-10
    print('verified population coefficients in point and conditional models')
    print('SD original',design['original'].std(0),'partition',base.std(0))


def main():
    test()
    d=data(stages=['pilot','WGBS','TAB'])
    assert index('pilot')==ROSTER
    design=basis()
    archive={};source=[];support=[];omissions=[]
    for stage in TYPES:screen(stage,d,design,archive,source,support,omissions)
    write(pd.DataFrame(support),TAB/'flank_basis_support.tsv.gz')
    write(pd.DataFrame(source),TAB/'flank_basis_samples.tsv.gz',float_format='%.12g')
    write(pd.DataFrame(omissions,columns=['dataset','depth','group','split','reason']),TAB/'flank_basis_missing.tsv')
    summarize(archive,'flank_basis')


if __name__=='__main__':
    p=ArgumentParser()
    p.add_argument('stage',choices=['test','all'])
    if p.parse_args().stage=='all':main()
    else:test()
