# investigations/direction/atlas_linear.py
"""Evaluate a mature cell mixture on the same linear scale as the pilot comparisons."""
from pilot_support import *
from atlas_orientation import counts

MAIN=['gain','loss','gain_both','gain_neither','gain_ac_loss','loss_ac_loss']
DEEP=['Granule','Golgi','MLI','MLI_Cdh22','Purkinje','Oligo','Bergmann']
GROUPING=['population','category','group','support','split']
BETA=['mean_T','strand_intercept','A','B','TM','D1','shift_A','shift_TM']


def matrix(d):
    z=strand_profiles(d['code']);shift=strand_profiles(d['shift'])
    return np.column_stack([np.ones(len(z)),z[:,[0,1,2,6]],shift[:,[0,2]]])


def tile_context(d):
    # Columns are total modification for two controls and two mutants in
    # each of the two adult DNA batches, retaining sex for every outcome.
    lookup={}
    for split in ORDER:
        design,pools=pop.age_indices(*map(int,split))
        assert not np.intersect1d(pools,design).size
        ctrl=pools[2];mut=pools[3]
        x=d['lab'][:,np.r_[ctrl,mut],0].astype(float)
        lookup[split]=x
    return lookup


def calculate(x,orientation,total,chrom):
    # Same observation support for every column in a comparison. A single
    # set of X'X matrices is reused across all outcomes.
    a=len(x)
    assert np.isfinite(orientation).all() and np.isfinite(total).all()
    p=x.shape[1]
    n=np.bincount(chrom,minlength=20)[1:]
    start=np.r_[0,n.cumsum()]
    assert start[-1]==a and (np.diff(chrom.astype(int))>=0).all()
    v=np.zeros((19,p,p+orientation.shape[1]))
    b=np.zeros((19,total.shape[1]))
    allcols=np.column_stack([x,orientation])
    for i,(l,r) in enumerate(zip(start[:-1],start[1:])):
        v[i]=x[l:r].T@allcols[l:r]
        b[i]=total[l:r].sum(0)
    if a-n.max()<80:return None
    def jack(w):
        s=w.sum(0,keepdims=True)
        return np.concatenate([s,s-w])
    g=jack(v)
    if np.linalg.cond(g[:,:,:p]).max()>1.e4:return None
    fits=np.linalg.solve(g[:,:,:p],g[:,:,p:])
    np.testing.assert_allclose(fits[0],np.linalg.lstsq(x,orientation,rcond=None)[0],atol=1.e-7)
    mu=jack(b)/jack(n)[:,None]
    return fits,mu


def atlas(which):
    src=read(TAB/'atlas_classes.tsv')
    names=sorted(src.category.unique())
    assert len(names)==12 and set(DEEP)<=set(names)
    result=[]
    for name in names:
        if which=='both':
            a=counts(name,0)+counts(name,1)
        else:a=counts(name,int(which))
        m=a[:,:,0]
        n=a[:,:,1]
        val=np.divide(100.*m,n,out=np.full_like(m,np.nan,dtype='f8'),where=n>0)
        result.append(val)
    v=np.stack(result,axis=1)
    return names,v


def measurements(d,x,normal,ages,which,normal_totals):
    names,levels=atlas(which)
    complete=np.isfinite(levels).all(axis=2)
    full_ok=ages
    full_mean=normal.mean(2)
    full_bias=normal[:,:,0]-normal[:,:,1]
    rates=levels.mean(2)
    raw=levels[:,:,0]-levels[:,:,1]
    k=names.index('Granule')
    assert full_bias.shape==(len(complete),2)
    sets=[('external','all',full_ok,None)]
    for j,name in enumerate(names):
        sets.append(('per_class',name,complete[:,j]&full_ok,[j,k]))
        if j!=k:sets.append(('paired',name,complete[:,j]&complete[:,k]&full_ok,[j,k]))
    if which=='both':
        shared=np.array([names.index(a) for a in DEEP])
        sets.append(('common','seven',complete[:,shared].all(1)&full_ok,shared))
    results=[];missing=[]
    for rule,name,available,cols in sets:
        if rule=='per_class':
            cols=[cols[0]]
        for g in MAIN:
            if rule in ['paired','common'] and g not in ['gain','loss']:continue
            if which!='both' and g not in ['gain','loss']:continue
            for s in ORDER:
                support=available&d['sets'][g,s]
                base=dict(population=which,category=name,group=g,support=rule,split=s,n=int(support.sum()))
                if support.sum()<100:
                    missing.append(dict(**base,reason='under 100'))
                    continue
                observed=d['chrom'][support]
                design=x[support]
                he=full_bias[support]
                controls=normal_totals[s][support]
                if cols is None:cols0=[]
                else:cols0=list(cols)
                z=np.column_stack([he,raw[support][:,cols0]])
                t=np.column_stack([full_mean[support],rates[support][:,cols0],controls])
                r=calculate(design,z,t,observed)
                if r is None:
                    missing.append(dict(**base,reason='weak or insufficient support'))
                    continue
                b,m=r
                for j,outcome in enumerate(['age7','age79',*[names[j] for j in cols0]]):
                    a=np.column_stack([m[:,j],b[:,:,j]])
                    for omit,y in enumerate(a):
                        results.append(dict(**base,outcome=outcome,omit=omit,**dict(zip(BETA,y))))
                for j,nm in enumerate(['ctrl_F','ctrl_M','mut_F','mut_M']):
                    for omit,y in enumerate(m[:,-4+j]):
                        results.append(dict(**base,omit=omit,outcome=nm,mean_T=y))
        print(which,name,rule,len(results),flush=True)
    return pd.DataFrame(results),pd.DataFrame(missing)


def load():
    d=data(fields=['masks','pos','code','shift','chrom','he','depth','lab','exact'],stages=['WGBS'])
    y=d['WGBS']
    n=y[:,:,:,1]
    t=np.divide(100.*y[:,:,:,0],n,out=np.full(n.shape,np.nan),where=n>0)
    age=t.reshape(len(t),2,2,2).mean(2)
    valid=d['exact']&np.isfinite(age).all((1,2))
    return d,matrix(d),age,valid


def summarize(df):
    # All entries are reconstructed on each chromosome omission. Targets
    # are equal-dyad means on the same exact panel, not the study's mean of
    # 500 bp windows. Control comparisons use only held-out outcome pools.
    total=[];by=[]
    index=pd.MultiIndex.from_product([ORDER,range(20)],names=['split','omit'])
    for (population,category,group,support),x in df.groupby(GROUPING[:-1]):
        columns=sorted(set(x.outcome))
        tag=dict(population=population,category=category,group=group,support=support)
        if x.split.nunique()!=4:continue
        cnt=x.drop_duplicates(['split','omit']).set_index(['split','omit']).reindex(index).n
        assert cnt.notna().all()
        y=x.pivot(index=['split','omit'],columns='outcome',values=BETA).reindex(index)
        assert y['mean_T'].notna().all().all()
        direct={}
        def item(m,outcome):
            z=y[m,outcome].to_numpy().reshape(4,20)
            assert np.isfinite(z).all()
            return z
        direct['delta_T']=sum(item('mean_T',a) for a in ['mut_F','mut_M'])/2-sum(
                            item('mean_T',a) for a in ['ctrl_F','ctrl_M'])/2
        for out in columns:
            for term in (['mean_T'] if out.startswith(('ctrl','mut')) else BETA):
                direct[out+'_'+term]=item(term,out)
        for term in BETA:
            if category in columns and category!='Granule' and 'Granule' in columns:
                direct['minus_granule_'+term]=item(term,category)-item(term,'Granule')
            if 'age7' in columns and 'age79' in columns:
                direct['age_change_'+term]=item(term,'age79')-item(term,'age7')
        for k,a in direct.items():
            total.append(dict(**tag,n_min=cnt.min(),n_max=cnt.max(),measurement=k,**ranges(a)))
            if k.endswith('_A') or k=='delta_T' or k.endswith('_mean_T'):
                by.append(dict(**tag,measurement=k,**{'omit'+str(i):z for i,z in enumerate(a.mean(0))}))
    write(pd.DataFrame(total),TAB/'atlas_slopes.tsv.gz',float_format='%.10g')
    write(pd.DataFrame(by),TAB/'atlas_slopes_omitted.tsv.gz',float_format='%.10g')


def main():
    d,x,normal,ok=load()
    normal_totals=tile_context(d)
    frames=[];absent=[]
    for lab in ['both','0','1']:
        a,z=measurements(d,x,normal,ok,lab,normal_totals)
        frames.append(a);absent.append(z)
    df=pd.concat(frames,ignore_index=True)
    assert not df.duplicated([*GROUPING,'omit','outcome']).any()
    write(df,TAB/'atlas_profiles.tsv.gz',float_format='%.10g')
    write(pd.concat(absent,ignore_index=True),TAB/'atlas_unsupported.tsv')
    summarize(df)
    view=df[(df.population=='both')&(df.support=='per_class')&df.group.isin(['gain','loss'])&
            df.category.eq(df.outcome)&df.omit.eq(0)]
    print(view.groupby(['group','category'])[['n','mean_T','A','TM','D1','B','shift_A']].mean().round(3).to_string())


if __name__=='__main__':main()
