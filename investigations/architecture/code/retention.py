# investigations/architecture/code/retention.py
"""Compare group mean contrasts and development at identical locus pairs."""
from maturation import *
from scipy.stats import t as tdist
from itertools import combinations, product

def null_diff(x,groups):
    """All assignments preserving genotype counts within specified strata."""
    labels=np.unique(groups)
    ng=len(x)//2
    assignments=[]
    for s in labels:
        idx=np.where(groups==s)[0]
        num=(idx>=ng).sum()
        assignments.append(list(combinations(idx,num)))
    vals=[]
    for assignment in product(*assignments):
        mut=np.array(sum(assignment,()))
        vals.append((2*x[mut].sum()-x.sum())/ng)
    return np.array(vals)
def exact_p(y,mark):
    era,late=np.split(y,2)
    if mark in ['mc','hmc','fraction','total']:
        early_groups=np.tile([0,0,1,1],2)
        late_groups=np.tile([0,1,2,3],2)
    else:
        assert len(y)==12
        early_groups=late_groups=np.zeros(6)
    a=null_diff(era,early_groups)
    b=null_diff(late,late_groups)
    mu=np.array([g.mean() for g in np.split(y,4)])
    return [(name,len(null),int((abs(null)>=abs(CON[name]@mu)-1e-9).sum())) for name,null in [
        ('P13',a),('adult',b),('interaction',(b[:,None]-a[None,:]).ravel())]]
def fieller(y):
    # Mutant age / control age, independent groups. Use a conservative minimum
    # df and a 97.5% interval so two prespecified readouts can be compared
    # without assuming independence between assays.
    groups=np.split(y,4)
    means=np.array([g.mean() for g in groups])
    vm=np.array([g.var(ddof=1)/len(g) for g in groups])
    model=np.stack([CON['controlAge'],CON['mutAge']])
    a,b=model@means
    va,vb=(model**2)@vm
    z=tdist.ppf(1-.025/2,min(map(len,groups))-1)
    A=a*a-z*z*va
    disc=a*a*b*b-A*(b*b-z*z*vb)
    lo,hi=((a*b-np.sqrt(disc))/A,(a*b+np.sqrt(disc))/A) if A>0 and disc>0 else (np.nan,np.nan)
    return dict(age_c=a,age_m=b,ratio=b/a,lib_lo=lo,lib_hi=hi)
def run():
    d=read('matched_samples.tsv')
    pairs=read('matched.tsv.gz')
    marks=['pc','transAB','raw_color','u10_near','u10_trans','trans_near','share','hmc','mc','fraction','total']
    rows=[];pval=[];contrasts=[];spatial=[]
    for form in ['mid','early','late']:
        subset=pairs[pairs.form==form]
        chrom=pd.get_dummies(subset.chrom).to_numpy(float)
        n=chrom.shape[1]
        samples=np.random.default_rng(4561).multinomial(n,np.repeat(1/n,n),5000)
        weights=samples@chrom.T
        weights/=weights.sum(axis=1)[:,None]
        r={}
        for mark in marks:
            g=d[(d.assay==mark)&(d.match==form)&(d['mode']=='value')]
            y=g['diff'].to_numpy()
            mu=np.array([v.mean() for v in np.split(y,4)])
            v=lambda name:subset[[mark+'_'+name+'_'+str(k) for k in range(4)]].to_numpy()
            mat=v('gain')-v('loss')
            np.testing.assert_allclose(mu,mat.mean(axis=0),atol=2e-6)
            b=weights@mat
            age=b@CON['controlAge']
            r[mark]=(b@CON['mutAge'])/age
            lo,hi=np.quantile(r[mark],[.025,.975])
            rows.append(dict(match=form,assay=mark,**fieller(y),chr_lo=lo,chr_hi=hi,sign_change=(np.sign(age)!=np.sign(age.mean())).mean()))
            for k,num,ge in exact_p(y,mark):pval.append([form,mark,k,num,ge,ge/num])
            for j,(arm,dat) in enumerate(zip(['gain','loss','diff'],[v('gain'),v('loss'),mat])):
                val=g[arm].to_numpy()
                for stage,c in CON.items():
                    stat=welch(np.split(val,4),c)
                    lo,hi=np.quantile(weights@dat@c,[.025,.975])
                    contrasts.append(dict(match=form,assay=mark,contrast=stage,arm=arm,**stat,chr_lo=lo,chr_hi=hi))
        for k in ('hmc','mc','u10_near','u10_trans','raw_color','fraction'):
            lo,md,hi=np.quantile(r['pc']-r[k],[.025,.5,.975])
            spatial.append([form,k,lo,md,hi])
    write(pd.DataFrame(rows),'development_ratios.tsv')
    write(pd.DataFrame(spatial,columns=['match','pc_minus','chr_lo','median','chr_hi']),'development_gaps.tsv')
    write(pd.DataFrame(pval,columns=['match','assay','contrast','assignments','absolute_ge','fraction']),'label_permutations.tsv')
    write(pd.DataFrame(contrasts),'arms.tsv')
    print(pd.DataFrame(rows).query("match=='mid'").round(4).to_string(index=False))
if __name__=='__main__':run()
