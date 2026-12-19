# investigations/evoc_strands/partition.py
"""Do strand changes in 5hmCG follow solely from a change of the amount modified?

Report ratios of sums of multilinear products over the same oriented
positions in all groups. Each term uses at most one proportion from a
given library and strand. No per-site log odds or zero replacement.
"""
from observed import *

GENOTYPES=['P12','adult']
SHARES=['H_per_T','M_per_T','untyped_per_T','H_per_assigned']
TARGETS=GENOTYPES+['normal','mut_age','interaction']


def oriented(z):
    return np.stack([z[...,0],z[...,1],z[...,0]-z[...,1],z.mean(-1)],axis=-1)


def support(ch,w):
    total=omission(ch,w)
    square=omission(ch,w**2)
    count=omission(ch,(w>0).astype(float))
    assert total.min()>0 and square.min()>0
    return dict(n=len(ch),positive=int(count[0]),weight_sum=total[0],effective=total[0]**2/square[0],
                least_omitted=total.min(),smallest_effective=(total**2/square).min())


def standardized(ch,z,k,across):
    # z contains fractions in the order early control, early mutant, late
    # control, late mutant. Replace the chosen total by its chemical component
    # once. Repeating over factors gives all derivatives of the product.
    if k=='H_per_assigned':
        t=z[...,1]+z[...,2]
        s=z[...,2]
    else:
        t=z[...,0]
        s=z[...,{'H_per_T':2,'M_per_T':1,'untyped_per_T':3}[k]]
    shape=t.shape
    assert shape==(len(ch),4,2) and s.min()>-1.e-10 and np.min(t-s)>-1.e-10
    weights=[]
    if across:
        w=t.prod((1,2))
        weights=[w]
        full=np.repeat(w[:,None],4,axis=1)
    else:
        pair=t.reshape(len(t),2,4).prod(2)
        weights=[pair[:,0],pair[:,1]]
        full=pair.repeat(2,axis=1)
    # Multiplication below refactors a polynomial only. Terms with zero
    # T have zero weight, and their unobserved conditional proportion is
    # never imputed. Evaluate the un-divided polynomial as a separate check.
    v=np.divide(s,t,where=t>0,out=np.zeros_like(t))*full[:,:,None]
    for i in range(4):
        other_t=t[:,i,::-1]*t[:,i^1].prod(1)[:,None]
        if across:other_t=other_t*t[:,[i^2,i^3]].prod((1,2))[:,None]
        np.testing.assert_allclose(v[:,i],s[:,i]*other_t,atol=1.e-12)
    info=[support(ch,a) for a in weights]
    level=omission(ch,v)/omission(ch,full)[:,:,None]
    scaled=100*oriented(level)
    contrast=changes(scaled.transpose(1,0,2)).transpose(1,0,2)
    if not across:
        contrast=contrast[:,:6]
    return contrast,info


def necessary(ch,z):
    T=z[...,0]
    H=z[...,2]
    # Conditional H fixed on each strand. Residual is the average excess
    # over retaining the control share, weighted by control T on both sides.
    # W = Tc_f * Tc_o. Each library x strand appears at most once.
    results={};props={}
    for j,age in [(0,'P12'),(2,'adult')]:
        c,m=T[:,j],T[:,j+1]
        h,g=H[:,j],H[:,j+1]
        w=c.prod(1)
        pred=(c*g-m*h)*c[:,::-1]
        shift=100*omission(ch,pred)/omission(ch,w)[:,None]
        results[age,'conditional_H_residual']=oriented(shift)
        props[age]=support(ch,w)
        # Necessary for common scaling of both strand levels relative to
        # zero, or of both unmodified fractions relative to one.
        gap_c=c[:,0]-c[:,1];gap_m=m[:,0]-m[:,1]
        for title,bound in [('proportional_T',0.),('proportional_unmodified',1.)]:
            a,b=abs(bound-c).mean(1),abs(bound-m).mean(1)
            h1,h0=gap_m*a,gap_c*b
            det=weighted(ch,np.column_stack([h1,h0]))
            # Report in pp, normalized by observed mean control T or U.
            d=weighted(ch,a)
            assert d.min()>0
            results[age,title]=100*(det[:,0]-det[:,1])/d
            # The determinant reduces to a paired product without F x O
            # terms from the same library.
            alt=(m[:,0]-bound)*(c[:,1]-bound)-(m[:,1]-bound)*(c[:,0]-bound)
            np.testing.assert_allclose(alt*(1-2*bound),h1-h0,atol=1.e-12)
    return results,props


def measures(ch,y,target,chemical,across):
    q=order(y,target)/100
    z,weights=standardized(ch,q,chemical,across)
    values=[];tags=[]
    for j,label in enumerate(EFFECTS[:z.shape[1]]):
        for h,side in enumerate(SIDES):
            tags.append((label,side));values.append(z[:,j,h])
    return np.stack(values,axis=1),tags,weights


def diagnostic(ch,y,target):
    q=order(y,target)/100
    z,weights=necessary(ch,q)
    values=[];tags=[]
    for (age,metric),v in z.items():
        if v.ndim==1:
            tags.append((age,metric));values.append(v)
        else:
            for h,side in enumerate(SIDES):
                tags.append((age,metric+'_'+side));values.append(v[:,h])
    return np.stack(values,axis=1),tags,[weights[a] for a in GENOTYPES]


def verify():
    # With a site-, side- and age-specific H share unchanged between
    # genotypes, transformations of T cannot create a genotype term.
    rng=np.random.default_rng(196351)
    m=19000
    x=rng.uniform(.07,.96,(m,4,2))
    p=rng.uniform(.1,.8,(m,2,2)).repeat(2,axis=1)
    ch=np.repeat(np.arange(1,20),m//19)
    for mod in [0,1]:
        x[:,1::2,:]=mod+(x[:,::2,:]-mod)*rng.uniform(.4,.97,(m,2,1))
        y=np.stack([x,x*(1-p),x*p,0*x],axis=3)
        for k in SHARES:
            for across in [True,False]:
                r,weights=standardized(ch,y,k,across)
                np.testing.assert_allclose(r[:,4:6],0.,atol=1.e-8)
        a,b=necessary(ch,y)
        for age in GENOTYPES:
            np.testing.assert_allclose(a[age,'conditional_H_residual'],0.,atol=1.e-9)
            np.testing.assert_allclose(a[age,['proportional_T','proportional_unmodified'][mod]],0.,atol=1.e-9)
    print('Identity tests passed for site-specific control shares and two scales.',flush=True)


def run():
    verify()
    store=defaultdict(dict)
    labels={};units=[];observations=[]
    for row,ch,y,a,target in subsets(*harmonized()):
        group,rule,name,screen,sex=[row[k] for k in ['group','rule','method','screen','sex']]
        if rule not in ['all1','all3'] or name=='all' or row['fewest_after_omit']<100:continue
        if name!='strong' and group not in ['gain','loss','stable']:continue
        for chem,scope in [*[(k,s) for k in SHARES for s in ['age','both']],('diagnostic','age')]:
            if (rule!='all1' or name!='strong') and chem not in ['H_per_T','diagnostic']:continue
            if scope=='both' and chem!='H_per_T' and group!='gain':continue
            if chem=='diagnostic':z,tags,support=diagnostic(ch,y,target)
            else:z,tags,support=measures(ch,y,target,chem,scope=='both')
            ident=rule,chem,scope
            labels.setdefault(ident,tags)
            assert labels[ident]==tags
            meta=dict(group=group,rule=rule,method=name,chemical=chem,weight=scope)
            info=dict(**meta,screen=screen,sex=sex)
            labels2=GENOTYPES if len(support)==2 else ['both']
            for when,count in zip(labels2,support,strict=True):
                units.append(dict(**info,stage=when,**count))
            if min(d['smallest_effective'] for d in support)<30:continue
            store[group,ident,name][screen,sex]=z
            for j,(effect,endpoint) in enumerate(tags):
                observations.append(dict(**info,effect=effect,endpoint=endpoint,estimate=z[0,j]))
    result=[]
    for (group,(rule,chem,scope),name),(effect,endpoint),values in table(store,labels):
        result.append(dict(group=group,rule=rule,method=name,chemical=chem,weight=scope,effect=effect,endpoint=endpoint,**values))
    out=pd.DataFrame(result)
    write(pd.DataFrame(units),OUTPUT/'partition_support.tsv.gz',float_format='%.12g')
    write(pd.DataFrame(observations),OUTPUT/'partition_slots.tsv.gz',float_format='%.12g')
    write(out,OUTPUT/'partition.tsv.gz',float_format='%.12g')
    print(out.query("method=='strong' and rule=='all1' and weight=='age' and chemical in ['H_per_T','diagnostic'] and effect=='adult'"
       " and group in ['gain','gain_KR','gain_Aclow','gain_KR_minus_gain_Aclow']").round(4).to_string(index=False))
    print(out.query("method=='strong' and rule=='all1' and weight=='both' and chemical=='H_per_T' and group=='gain'").pivot(
       index=['chemical','endpoint'],columns='effect',values='value').round(3).to_string())


if __name__=='__main__':run()
