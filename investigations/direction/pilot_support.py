# investigations/direction/pilot_support.py
"""Falsifications for the pilot genotype effect at independently defined sites.

Keep dropout and selection explicit. Same-strand subtraction can be
measured on much more of the genome than four-call matching. Treat the
latter's very small size as an uncertainty, never as grounds to impute
the missing observations from another genotype.
"""
from pilot_all import *
from summarize import ranges
import pysam
from grid import motifs
import scipy.special as sc

CHRS=np.arange(1,20)
PRIMARY=['gain','loss','gain_both','gain_neither','gain_ac_loss','loss_ac_loss']
CONTROLS=[-500,-250,-157,-100,-75,-52,-36,-21,-17,-12,-9,9,12,17,21,36,52,75,100,157,250,500]
SIMPLE=['both','opposed','Astrong','TMstrong','shift']
STRATA=['same_observed','same_one','same_one_each','all_four','fully_paired_once']

REPEATS=['paired','any','any_reference']
SLABEL=['pilot','naive','level_removed','age','pseudo7','pseudo79','fixed_odds','fixed_odds_nano','coverage']
BLOCK=['all_A','both','opposed','Astrong','TMstrong','shift']
NAMES=['intercept','A','B','TM','D1','shift_A','shift_TM']


def prepare_all():
    d=data(stages=['WGBS','pilot'])
    assert index('pilot')==ROSTER
    w=d['WGBS']
    p=d['pilot']
    q=np.divide(100.*p[:,:,:,0],p[:,:,:,1],out=np.full(p.shape[:3],np.nan),where=p[:,:,:,1]>0)
    h=np.divide(100.*w[:,:,:,0],w[:,:,:,1],out=np.full(w.shape[:3],np.nan),where=w[:,:,:,1]>0)
    signal=h.reshape(len(h),2,2,2)
    he=signal.mean(2)
    supported=d['exact']&(w[:,:,:,1].min((1,2))>0)
    # Half-read smoothing stabilizes a model of the local log odds.
    # We use it only to predict a possible change under saturation.
    m=w[:,:2,:].sum(1)
    smooth=(m[:,:,0]+.5)/(m[:,:,1]+1.)
    k=imbalance(smooth)
    nanopore,_=ont(d)
    u=d['nano'].reshape(len(q),2,2,2,7).sum(axis=(1,2),dtype='i4')
    prob=(u[:,:,:2].sum(2)+.5)/(u[:,:,:3].sum(2)+1.)
    f=imbalance(prob)
    z=strand_profiles(d['code']);x=strand_profiles(d['shift'])
    design=np.column_stack([np.ones(len(z)),z[:,[0,1,2,6]],x[:,[0,2]]])
    assert set(np.unique(d['chrom']))==set(CHRS)
    return d,q,p[:,:,:,1].astype(int),he,supported,design,k,f


def imbalance(y):
    a=y[:,0]*(1-y[:,1]);b=y[:,1]*(1-y[:,0])
    assert (a+b).min()>0
    return (a-b)/(a+b)


def asymmetry(k,t):
    # For marginal means t+x and t-x, odds ratio R and k=(R-1)/(R+1),
    # x=k*(t*(1-t)+x*x). The root continuous at k=0 is given below.
    assert np.min(t)>=0 and np.max(t)<=1. and (abs(k)<=1.).all()
    a=t*(1.-t)
    h=4*k*a/(1+np.sqrt(np.maximum(0,1-4*k*k*a)))
    assert np.all((t+abs(h)/2)<=1+1.e-10) and np.all((t-abs(h)/2)>=-1.e-10)
    return h


def verify():
    rng=np.random.default_rng(3113)
    rates=rng.uniform(0,1,size=(10000,2))
    s=imbalance(rates)
    np.testing.assert_allclose(asymmetry(s,rates.mean(1)),rates[:,0]-rates[:,1],atol=1e-10)
    for c in [0.,.05,.5,.95,1.]:
        t=np.repeat(c,len(s))
        y=asymmetry(s,t)
        if 0<c<1:
            back=np.stack([t+y/2,t-y/2],axis=1)
            np.testing.assert_allclose(imbalance(back),s,atol=1e-8)
        else:np.testing.assert_array_equal(y,0)
    print('Saturation prediction reproduces actual asymmetry from its odds and mean.')


def membership(d):
    for b,ids in PAIR.items():
        for early in [1,2]:
            screen=str(early)+str(3-b)
            for group in PRIMARY:
                members=d['sets'][group,screen]
                yield dict(pair=b,screen=screen,group=group),ids,members


def fit_by_chrom(x,y,ch):
    """Return all and leave-one-chromosome-out coefficients on the same loci."""
    n=x.shape[1]
    a=np.zeros((19,n,n+y.shape[1]))
    total=np.bincount(ch,minlength=20)[1:]
    assert total.sum()==len(x) and ch.min()>=1 and ch.max()<=19
    arr=np.column_stack([x,y])
    start=np.r_[0,np.cumsum(total)]
    assert np.all(np.diff(ch.astype(int))>=0)
    for i,(l,r) in enumerate(zip(start[:-1],start[1:])):
        a[i]=x[l:r].T@arr[l:r]
    b=a.sum(0,keepdims=True)
    z=np.concatenate([b,b-a])
    if np.linalg.cond(z[:,:,:n]).max()>1.e4:raise ArithmeticError('poor conditioning')
    coef=np.linalg.solve(z[:,:,:n],z[:,:,n:])
    np.testing.assert_allclose(coef[0],np.linalg.lstsq(x,y,rcond=None)[0],atol=1.e-8)
    return coef


def chrom_series(d,indices,q,n,he,valid,x,k,f):
    ctrl,mut=indices
    batch=ADULT[ctrl]
    # The other batch supplies two sex-specific libraries of each genotype.
    lab=d['lab'][:,8:,0].reshape(len(q),2,2,2).astype(float).mean(2)[:,:,2-batch]
    v=lab/100.
    offset=100*(asymmetry(k,v[:,1])-asymmetry(k,v[:,0]))
    ont_offset=100*(asymmetry(f,v[:,1])-asymmetry(f,v[:,0]))
    shared=np.minimum(n[:,ctrl],n[:,mut])
    delta=q[:,mut]-q[:,ctrl]
    complete=valid&d['nano_main']
    both=shared.min(1)>0
    subsets=[shared.max(1)>0,(shared.max(1)>0)&~both,
             (shared.max(1)>0)&(n[:,[ctrl,mut]].max((1,2))==1),both,
             (n[:,[ctrl,mut]]==1).all((1,2))]
    for label,mask in zip(STRATA,subsets):
        base=v[:,1]-v[:,0]
        # Use one estimate that can exploit imbalance in strand sampling
        # and another one that subtracts the expected dyad-level change.
        adj=transform(delta,shared,100*base)
        naive=transform(delta,shared,np.zeros(len(v)))
        side=(shared[:,0]>0).astype(int)-(shared[:,1]>0).astype(int)
        age=he[:,1]-he[:,0]
        # Directional prediction from normal aging and two exact coverage
        # placebos. Both normal ages share a coverage requirement here.
        out=np.column_stack([adj,naive,naive-adj,age[:,0]-age[:,1],
           np.where(valid,2*side*(he[:,0].mean(1)-he[:,1].mean(1)),np.nan),
           np.where(valid,2*side*(he[:,1].mean(1)-he[:,0].mean(1)),np.nan),
           offset,ont_offset,side])
        # The two directional errors from using the wrong age average to
        # estimate a change are exact negatives. They are stress tests.
        yield label,mask,complete,out
    for stage,ref in enumerate(['age7','age79']):
        # Apply the *different* pilot masks individually to one age-matched
        # reference. The normal outcome and control stay the same for both.
        e=he[:,stage]
        r=he[:,1-stage].mean(1)
        other=lab.mean(1)
        def masked(t,ix,prior):
            available=np.where(valid[:,None],n[:,ix],0)
            real=np.where(available>0,t,np.nan)
            return transform(real,available,np.where(valid,prior,0.))
        naive=np.full(len(e),50.)
        bothq=[masked(e,j,r) for j in [ctrl,mut]]
        bothn=[masked(e,j,naive) for j in [ctrl,mut]]
        bothl=[masked(e,j,other) for j in [ctrl,mut]]
        for ident,j in enumerate([ctrl,mut]):
            measured=n[:,j]>0
            shift=(measured[:,0].astype(int)-measured[:,1].astype(int))
            age=he[:,1]-he[:,0]
            diff=e[:,0]-e[:,1]
            z=np.column_stack([bothq[ident],bothn[ident],bothl[ident],age[:,0]-age[:,1],
                               bothq[ident]-diff,bothl[ident]-diff,offset,ont_offset,shift])
            yield 'transfer_'+ref+['_ctrl','_mut'][ident],(n[:,j].max(1)>0)&valid,complete,z


def effects(records,info):
    data=[]
    for key,values in records.items():
        mode,group,coverage=key
        obs=sorted(values)
        if len(obs)<4:continue
        assert obs==['11','12','21','22']
        a=np.stack([values[i] for i in obs])
        assert a.shape==(4,20,len(NAMES),len(SLABEL))
        result=ranges(a)
        for j,p in enumerate(NAMES):
            for k,q in enumerate(SLABEL):
                if not np.isfinite(a[:,:,j,k]).all():continue
                v=a[:,0,j,k]
                # Screen suffix 2 supplies the measurements in pair 1.
                data.append(dict(mode=mode,group=group,coverage=coverage,feature=p,response=q,
                     pair1=v[[1,3]].mean(),pair2=v[[0,2]].mean(),
                     **{l:d[j,k] for l,d in result.items()}))
    return pd.DataFrame(data)


def run():
    verify()
    d,q,n,he,valid,x,k,f=prepare_all()
    results=defaultdict(dict)
    meta=[]
    for b,ids in PAIR.items():
        for label,mask,deep,z in chrom_series(d,ids,q,n,he,valid,x,k,f):
            for condition in ['pilot','common']:
                use=mask.copy()
                if condition=='common':use&=deep
                # Without the extra external coverage restriction, show
                # only quantities defined at all included positions.
                columns=np.array([0,1,2,8]) if condition=='pilot' else np.arange(len(SLABEL))
                for info,q0,members in membership(d):
                    if q0!=ids:continue
                    subset=use&members
                    e=dict(**info,mode=label,coverage=condition,n=int(subset.sum()),
                           minimum_chrom=int(subset.sum()-np.bincount(d['chrom'][subset],minlength=20).max()))
                    if e['minimum_chrom']<100:
                        meta.append(dict(**e,skip='fewer than 100 shared sites after omission'))
                        continue
                    y=z[subset][:,columns]
                    assert np.isfinite(y).all()
                    beta=fit_by_chrom(x[subset],y,d['chrom'][subset])
                    full=np.full((20,len(NAMES),len(SLABEL)),np.nan)
                    full[:,:,columns]=beta
                    results[label,info['group'],condition][info['screen']]=full
                    meta.append(dict(**e,skip=''))
        print('pair',b,len(meta),flush=True)
    for name in ['age7','age79']:
        for g in PRIMARY:
            for condition in ['pilot','common']:
                ctrl=results.get(('transfer_'+name+'_ctrl',g,condition),{})
                mut=results.get(('transfer_'+name+'_mut',g,condition),{})
                if ctrl and mut:
                    for s in set(ctrl).intersection(mut):
                        results['transfer_'+name+'_difference',g,condition][s]=mut[s]-ctrl[s]
    out=effects(results,meta)
    write(pd.DataFrame(meta),TAB/'pilot_shared_support.tsv')
    write(out,TAB/'pilot_shared_effects.tsv.gz',float_format='%.10g')
    show=out.query("feature=='A' and response in ['pilot','naive','fixed_odds','fixed_odds_nano','age'] and group in ['gain','loss','gain_both']")
    print(show.pivot(index=['mode','coverage','group'],columns='response',values='value').round(3).to_string(),flush=True)


if __name__=='__main__':run()
