# investigations/evoc_strands/observed.py
"""Actual modified fractions on each strand at common CpGs in all measured pools."""
from chemistry import *
from sides import masks
import itertools

TESTED=['strong','aligned','opposed','strong_TET','shift','all']
SIDES=['favored','other','gap','mean']
CASE='gain_KR'
COMPARE='gain_Aclow'
DIFFERENCES=[(CASE,COMPARE),('gain','loss'),('gain','stable'),(CASE,'gain_neither_noac'),(COMPARE,'gain_neither_noac')]
KEEP=['all1','all3','joint1','joint3','within3']


def harmonized():
    d,lib,z=extract()
    v,n=percentages(z)
    other,p,count,_=em.decode()
    pd.testing.assert_frame_equal(other,d)
    mapping=read(R/'investigations/cohorts/results/deep_EM_evoC.tsv')
    persons=mapping.groupby('sample').size()
    assert len(persons)==8 and (persons==3).all()
    keys=mapping.set_index('sample').em_sample.to_dict()
    roster=[em.SAMPLES.index(keys[s]) for s in lib.sample_id[8:]]
    assert roster==[2,3,0,1,6,7,4,5]
    return d,lib,v,n,p[:,roster],count[:,roster]


def subsets(d,lib,v,n,p,c):
    ch=d.chrom.str[3:].astype('i4').to_numpy()
    key=ch.astype('i8')*10**9+d.start
    x=matrix(d)
    orientations=masks(x)
    common=n.min((1,2))
    shared=np.minimum(common,c.min((1,2)))
    for screen,sex,ids in assignments(lib):
        u=raw_sets(d,screen)
        status=np.min(n[:,ids],axis=(1,2))
        assert np.all(common<=status)
        pools=lib.sample_id.iloc[ids].tolist()
        for group in GROUPS:
            for rule in KEEP:
                if rule=='within3' and group not in ('gain',CASE,COMPARE):continue
                depth=common if rule.startswith('all') else shared if rule.startswith('joint') else status
                eligible=u[group]&(depth>=int(rule[-1]))
                for label in TESTED:
                    if label!='strong' and rule in ['within3','joint1','joint3']:continue
                    if label in ['shift','strong_TET'] and group not in ['gain','stable','loss']:continue
                    mask,direction=orientations[label]
                    i=np.flatnonzero(eligible&mask)
                    possible=np.bincount(ch[i],minlength=20)
                    meta=dict(group=group,rule=rule,method=label,sex=sex,screen=screen)
                    info=dict(**meta,sites=len(i),windows=len(np.unique(key.values[i])),eligible=int((u[group]&mask).sum()),
                        fewest_after_omit=len(i)-possible.max(),forward=int((direction[i]>0).sum()),
                        **dict(zip(EFFECTS[:4],pools)))
                    target=(direction[i]<0).astype('i4')
                    y=v[i][:,ids]
                    if rule.startswith('joint'):a=p[i][:,ids[2:]-8]
                    else:a=None
                    yield info,ch[i],y,a,target


def order(y,target):
    # Within a CpG we compare the strand selected on external measurements
    # with the other one for every age, genotype and chemistry.
    j=np.arange(len(y))
    result=np.stack([y[j,:,target],y[j,:,1-target]],axis=2)
    assert result.shape==y.shape and np.isfinite(result).all()
    return result


def omission(ch,data):
    assert np.isfinite(data).all()
    b=ch.searchsorted(np.arange(1,21))
    assert b[0]==0 and b[-1]==len(ch) and (np.diff(ch)>=0).all()
    contributions=np.stack([data[l:r].sum(0) for l,r in zip(b[:-1],b[1:])])
    full=np.sum(contributions,0,keepdims=True)
    return np.concatenate([full,full-contributions])


def weighted(ch,data,weight=None):
    if weight is None:weight=np.ones(len(data))
    assert weight.shape==(len(data),) and weight.min()>=0
    extra=(1,)*(data.ndim-1)
    density=weight.reshape((-1,*extra))
    denom=omission(ch,density)
    if denom.min()<=0:raise ValueError('No support')
    return omission(ch,data*density)/denom


def projections(ch,y,a,sign):
    x=order(y,sign)
    mean=weighted(ch,x)
    assert mean.shape==(20,4,2,4)
    sums=changes(mean.transpose(1,0,2,3)).transpose(1,0,2,3)
    np.testing.assert_allclose(sums[...,0],sums[...,1:].sum(-1),atol=1.e-8)
    tags=[];values=[]
    for j,effect in enumerate(EFFECTS):
        for k,chem in enumerate(MEASURED):
            z=sums[:,j,:,k]
            tags.append((effect,chem));values.append(z)
        z=sums[:,j,:,1]-.5*sums[:,j,:,0]
        tags.append((effect,'M_minus_halfT'));values.append(z)
    if a is not None:
        joint=weighted(ch,order(a,sign))
        for j,effect in enumerate(['adult_ctrl','adult_mut','adult']):
            F=joint[:,j] if j<2 else joint[:,1]-joint[:,0]
            tags.append((effect,'EM'));values.append(F)
            tags.append((effect,'evoC_minus_EM'));values.append(sums[:,EFFECTS.index(effect),:,0]-F)
    yy=np.stack(values,axis=1)
    result=np.stack([yy[:,:,0],yy[:,:,1],yy[:,:,0]-yy[:,:,1],yy.mean(2)],axis=-1)
    assert result.shape==(20,len(tags),4)
    return result, tags


def table(by,extra):
    for first,second in DIFFERENCES:
        for (group,*others),vals in list(by.items()):
            if group==first and (second,*others) in by:
                other=by[second,*others]
                by[first+'_minus_'+second,*others]={k:v-other[k] for k,v in vals.items() if k in other}
    for q,records in by.items():
        if len(records)!=8:continue
        options=[(s,sex) for s in ['11','12','21','22'] for sex in 'FM']
        a=np.stack([records[p] for p in options])
        assert a.shape[0:2]==(8,20)
        adj=a.mean(0)
        low=adj[0]-t.ppf(.975,18)*np.sqrt(18)*np.std(adj[1:],axis=0)
        high=2*adj[0]-low
        for j,tag in enumerate(extra[q[1]]):
            effect=tag[0]
            pools={}
            if effect.startswith(('P12','adult')):
                samples=a.reshape(2,2,2,20,*a.shape[2:])[:,:,:,0,j]
                observed=samples.mean(1 if effect.startswith('P12') else 0)
                pools={sex+str(2-k):observed[k,h] for k in [0,1] for h,sex in enumerate('FM')}
                np.testing.assert_allclose(np.mean(list(pools.values()),axis=0),adj[0,j],atol=1.e-8)
                hw=t.ppf(.975,3)*np.std(list(pools.values()),axis=0,ddof=1)/2
                pools.update(pool_lo=adj[0,j]-hw,pool_hi=adj[0,j]+hw)
            yield q,tag,dict(value=adj[0,j],lo=low[j],hi=high[j],minimum=a[:,0,j].min(0),
                  maximum=a[:,0,j].max(0),**pools)


def run():
    obs=[];support=[];by=defaultdict(dict);fields={}
    for row,ch,y,a,direction in subsets(*harmonized()):
        support.append(row)
        if row['fewest_after_omit']<100:continue
        v,tags=projections(ch,y,a,direction)
        rule=row['rule'];screen=row['screen']
        fields.setdefault(rule,tags)
        assert fields[rule]==tags
        by[row['group'],rule,row['method']][screen,row['sex']]=v
        for i,(effect,tag) in enumerate(tags):
            obs.append(dict(**{k:row[k] for k in ['group','rule','method','screen','sex','sites']},
                  effect=effect,chemical=tag,**dict(zip(SIDES,v[0,i]))))
        if len(obs)%2000==0:print(len(obs),row,flush=True)
    outputs=[]
    for (group,rule,method),(effect,field),values in table(by,fields):
        for j,s in enumerate(SIDES):
            outputs.append(dict(group=group,rule=rule,method=method,effect=effect,chemical=field,side=s,
                     **{k:v[j] for k,v in values.items()}))
    result=pd.DataFrame(outputs)
    write(pd.DataFrame(support),OUTPUT/'rates_support.tsv.gz')
    write(pd.DataFrame(obs),OUTPUT/'rates_by_screen.tsv.gz',float_format='%.12g')
    write(result,OUTPUT/'rates.tsv.gz',float_format='%.12g')
    print(result.query("rule=='all1' and method=='strong' and group in ['gain','gain_KR','gain_Aclow'] and chemical in ['T','H','M']").pivot(
          index=['group','chemical','side'],columns='effect',values='value').round(3).to_string())
    print(result.query("rule in ['joint1','joint3'] and method=='strong' and group=='gain' and chemical in ['T','EM','evoC_minus_EM'] and effect=='adult'").round(3).to_string(index=False))


if __name__=='__main__':run()
