# reviews/synthesis_maturation/code/compare.py
"""Range bounds and calibrated younger substitutions for nested CG and CAC profiles."""
from model import *
import re,sys
from functools import lru_cache

T=R/'verification/regions/assignments.tsv'
WEIGHT_MODES=['raw_U','original','ring']
LAB=['P12_C','P12_M','adult_C','adult_M']
TESTED=['core','mid','outer','core_mid','core_outer']
TRANSFORM=np.array([[1,0,0],[0,1,0],[0,0,1],[1,-1,0],[1,0,-1]])
BOOT=np.vstack([np.ones(19,dtype=int),np.random.default_rng(SEED).multinomial(19,np.full(19,1/19),size=REPS)])

def summary(obs):
    lo,hi=np.quantile(obs[1:],[.025,.975])
    return dict(mean=obs[0],lo=lo,hi=hi)
def class_names(tag):
    if tag=='lab':return []
    n=int(re.fullmatch(r'c(\d+)(?:_depth\d+)?(?:_halves)?',tag)[1])
    return SOURCES[:n]
def laboratory(code):
    if code=='cac':
        return {n:{'adult_C':'ctrl','adult_M':'mut'} for n in read(T)['column']}
    grid,scr=samples()
    inds=grid.set_index('sample_id').offset
    names=['P12_control','P12_mutant','adult_control','adult_mutant']
    return {a:dict(zip(LAB,[f'T{inds.loc[r[n]]}' for n in names])) for a,r in scr.iterrows()}
def groups(code,tag):
    classes=class_names(tag)
    if code=='cac':
        if tag=='lab':return {}
        return dict(adult=classes)
    d={'laboratory':['P12_C','adult_C']}
    if tag=='lab':return d
    d['ages']=AGES+['Granule']
    d['ages_lab']=d['ages']+d['laboratory']
    if len(classes)>=7:
        d['adult']=classes
        d['combined']=classes+AGES+d['laboratory']
        d['external']=classes+AGES
        if len(classes)==12:
            d['combined7']=classes[:7]+AGES+d['laboratory']
    if tag.endswith('halves'):
        d['split_granule']=classes[1:]+HALVES+AGES+d['laboratory']
    return d

def extract(code):
    p,w=definitions()
    m=par(KEEP/f'{code}.parquet')
    assignments=laboratory(code)
    levels=[]
    denominators=[]
    origin=[]
    gap=[]
    for tag,a in m.groupby('coverage',sort=False):
        valid=a[[z+'_n' for z in BANDS]].min(axis=1)>0
        v=a.loc[valid].set_index('row').copy()
        if code=='cac' and tag=='c12':
            assert len(v)==1 and not w[w.comparison.eq('raw_U')].row.isin(v.index).any()
            print('CAC c12 unusable in every panel. One row in all 3 bands.',flush=True)
            continue
        cols=class_names(tag)+((AGES if tag!='lab' else []) if code=='cg' else [])
        if tag.endswith('halves'):cols+=HALVES
        count=['core_n','mid_n','outer_n']
        for (kind,assignment,arm),sub in w.groupby(['comparison','assignment','group'],sort=False):
            s=sub[sub.row.isin(v.index)]
            if not len(s):raise ValueError(f'No support {code} {tag} {kind} {assignment} {arm}')
            x=v.loc[s.row]
            ch=p.loc[s.row,'chr_n'].to_numpy()
            wt=s.w.to_numpy()
            key=dict(code=code,support=tag,panel=kind,assignment=assignment,arm=arm)
            den=dict(n=len(x),possible=len(sub),mass=wt.sum(),ess=wt.sum()**2/np.sum(wt**2),
                     max_weight=wt.max()/wt.sum(),chroms=np.unique(ch).size,**x[count].sum().to_dict())
            denominators.append({**key,**den})
            pairs=assignments[assignment]
            labels=list(pairs)+cols
            actual=list(pairs.values())+cols
            for z in BANDS:
                val=x[[z+'_'+k for k in actual]].to_numpy(dtype=float)
                assert np.isfinite(val).all()
                vbar=np.average(val,axis=0,weights=wt)
                levels.append(dict(**key,band=z,**dict(zip(labels,vbar))))
                sums=np.column_stack([np.bincount(ch,weights=wt*t,minlength=20)[1:] for t in np.column_stack([np.ones(len(x)),val]).T])
                np.testing.assert_allclose(sums[:,1:].sum(axis=0)/sums[:,0].sum(),vbar)
                for j,row in enumerate(sums,1):
                    origin.append(dict(**key,band=z,chrom=j,weight=row[0],**dict(zip(labels,row[1:]))))
    lev=write(levels,f'{code}_levels.tsv')
    write(denominators,f'{code}_support.tsv')
    write(origin,f'{code}_sums.tsv.gz')
    old=read(D/'effects.tsv.gz')
    lab=lev[lev.support=='lab'].copy()
    lab['observed']=lab.adult_M-lab.adult_C
    outcome='adult_T' if code=='cg' else 'CAC'
    prev=old[(old.outcome==outcome)&(old['mask']=='windows')].set_index(['spec','comparison','zone'])
    reconstructed=lab.groupby(['panel','arm','band'])['observed'].mean()
    gaps=[abs(prev.at[k,'effect']-x) for k,x in reconstructed.items()]
    print('Reproduced all unrestricted',outcome,len(gaps),'max absolute difference',max(gaps))
    assert max(gaps)<1.e-5

def summarize(code):
    # All retained weighted sums are small enough for direct reruns without HPC inputs.
    origin=read(OUT/f'{code}_sums.tsv.gz')
    summ=[]
    screens=[]
    dose=[]
    by_age=[]
    limit=[]
    labels=['adult_C','adult_M']
    if code=='cg':labels=LAB
    for (tag,k),a in origin.groupby(['support','panel'],sort=False):
        base=dict(code=code,support=tag,panel=k)
        if code=='cg' and tag=='c12_depth5' and k=='ring':
            print('No interval reported for c12 ring. Only four chromosomes in one assignment and empty bootstrap replicates.')
            continue
        grps=groups(code,tag)
        cand=list(dict.fromkeys(labels+[name for g in grps.values() for name in g]))
        pairs=COEFF[k]
        stages=[]
        for sc,x in a.groupby('assignment'):
            z=x.set_index(['arm','band','chrom'])
            assert z.index.is_unique
            grid=pd.MultiIndex.from_product([pairs,list(BANDS),range(1,20)])
            z=z.reindex(grid)[['weight']+cand]
            assert z.notna().all(axis=None)
            u=z.to_numpy().reshape(2,3,19,1+len(cand))
            y=BOOT@u
            if y[...,0].min()<=0:raise ValueError(f'Bootstrap without arm {sc}, {tag}, {k}')
            levels=y[...,1:]/y[...,0,None]
            # shape (draw, arm, band, profile) before adding the between-arm test.
            stages.append(levels.transpose(2,0,1,3))
        cube=np.stack(stages)
        assert cube.shape[:4]==(8,REPS+1,2,3)
        z=np.concatenate([cube,cube[:,:,1:2]-cube[:,:,0:1]],axis=2)
        z=np.einsum('ij,sbakj->sbaki',TRANSFORM,np.swapaxes(z,-1,-2),optimize=True).swapaxes(-1,-2)
        assert z.shape==(8,REPS+1,3,5,len(cand))
        obs=z[...,cand.index('adult_M')]-z[...,cand.index('adult_C')]
        coordinates=[*pairs,'difference']
        for i,g in enumerate(coordinates):
            for j,b in enumerate(TESTED):
                for profile in cand+['effect']:
                    x=obs[:,:,i,j] if profile=='effect' else z[:,:,i,j,cand.index(profile)]
                    summ.append(dict(**base,arm=g,band=b,profile=profile,**summary(x.mean(axis=0))))
        for ref,cls in grps.items():
            if len(cls)<2:continue
            candidates=z[:,:,:,:,[cand.index(t) for t in cls]]
            # An upper bound on how far an arbitrary change in profile weights can move
            # each linear contrast, permitting different mixtures in the eight assignments.
            span=np.ptp(candidates,axis=-1)
            for i,g in enumerate(coordinates):
                for j,b in enumerate(TESTED):
                    d=obs[:,:,i,j]
                    t=span[:,:,i,j]
                    key=dict(**base,ref=ref,arm=g,band=b)
                    for sc,r,label in zip(sorted(a.assignment.unique()),range(8),candidates[:,0,i,j,:]):
                        screens.append(dict(**key,assignment=sc,low=cls[np.argmin(label)],high=cls[np.argmax(label)],
                                            observed=d[r,0],span=t[r,0],excess=abs(d[r,0])-t[r,0]))
                    for name,quantity in [('observed',d.mean(0)),('span',t.mean(0)),('excess',np.abs(d.mean(0))-t.mean(0))]:
                        limit.append(dict(**key,metric=name,**summary(quantity)))
        print(base,'effects at three bands',obs[:,0,:,:3].mean(0).round(3).tolist(),flush=True)
        if code!='cg' or tag not in ['c1_depth5','c7_depth5','c12_depth5','lab']:continue
        # Calibrate the substitution on the average KR core, with no reliance on observed cell counts.
        fits=[('P12_C','adult_C')]
        if tag!='lab':fits+=[('P7','Granule'),('P21','Granule'),('P7','P21')]
        for earlier,later in fits:
            shift=(z[...,cand.index(earlier)]-z[...,cand.index(later)]).mean(0)
            d=obs.mean(0)
            for i,g in enumerate(coordinates):
                for j,b in enumerate(TESTED):
                    by_age.append(dict(**base,young=earlier,mature=later,arm=g,band=b,**summary(-shift[:,i,j])))
            for method,j0 in [('core',0),('core_outer',4)]:
                slope=d[:,0,j0]/shift[:,0,j0]
                # Standalone offset equals zero in the first case. The second case
                # is calibrated on the first group's core AND outer band.
                bias=d[:,0,0]-slope*shift[:,0,0] if method=='core_outer' else np.zeros(len(slope))
                for i,g in enumerate(coordinates[:2]):
                    for j,b in enumerate(TESTED[:3]):
                        pred=shift[:,i,j]*slope+bias
                        for label,q in [('fraction',slope),('offset',bias),('observed',d[:,i,j]),
                                        ('prediction',pred),('residual',d[:,i,j]-pred)]:
                            dose.append(dict(**base,young=earlier,mature=later,fit=method,arm=g,band=b,metric=label,
                                             outside=np.mean((slope[1:]<0)|(slope[1:]>1)),**summary(q)))
    write(summ,f'{code}_profiles.tsv')
    write(screens,f'{code}_assignments.tsv.gz')
    write(limit,f'{code}_bounds.tsv')
    if code=='cg':
        write(by_age,'age_effects.tsv')
        write(dose,'younger_predictions.tsv')

if __name__=='__main__':
    code=sys.argv[1]
    assert code in ['cg','cac']
    if len(sys.argv)==2:extract(code)
    summarize(code)
