# investigations/direction/mature.py
"""Common genomic support for contrasts of large normal gains in two chromatin groups."""
from panel import *
from paired import ont
from atlas_orientation import counts
from atlas_linear import DEEP
from slopes import blocks

ALL=sorted(read(TAB/'atlas_classes.tsv').category.unique())
SAMPLES=[f'evo{i}' for i in range(16)]
PUB=['he7','he79','nano']
ROWS=['H3K4me3_RING1B','H3K27ac_loss']
SELECTIONS=['shared','separate']
SUPPORT=['all','no_repeat','distal','confirm_marks','tails_union','loss_only']
SEED=134820
BOOT=5000


def sum_rows(a,first):
    return np.add.reduceat(a,first,axis=0)


def mean_windows(values,first,observed):
    # Columns can have separate missingness. Carry a denominator for each.
    a=np.where(observed,values,0.)
    n=sum_rows(observed,first)
    v=np.divide(sum_rows(a,first),n,out=np.full_like(n,np.nan,dtype='f8'),where=n>0)
    assert np.array_equal(np.isfinite(v),n>0)
    return v,n


def prepare():
    d=data(fields=['pos','region','chrom','lab','he','depth','nano','nano_main','exact','masks'],stages=['pilot'])
    key=d['chrom'].astype('i8')*10**9+d['region']
    first,n=blocks(key)
    assert n.min()>=5 and len(n)==131550
    q=pd.read_parquet(LAB,use_threads=False).copy()
    q['index_key']=q.chrom.str[3:].astype('i8')*10**9+q.start
    q=q.set_index('index_key').loc[key[first]].reset_index(drop=True)
    assert np.all(d['pos']//500==d['region']//500)
    np.testing.assert_array_equal(q.n,n)
    z=pd.read_parquet(tiles.KEEP/'panel.parquet',columns=['chrom','start','k4_d0','k4_d1','ring_extra_d',
              'ac_d0','ac_d1','ac_d2'],use_threads=False)
    np.testing.assert_array_equal(z[['chrom','start']].values,q[['chrom','start']].values)
    for k in ['k4_d0','k4_d1','ring_extra_d','ac_d0','ac_d1','ac_d2']:q[k]=z[k]
    for name in ['gain','loss','gain_both','gain_ac_loss']:
        for s in ORDER:
            flag=q[name+s] if name in ['gain','loss'] else q['gain'+s]&q['flag_'+name[5:]]
            np.testing.assert_array_equal(np.repeat(flag,n),d['sets'][name,s])
    assert not q.duplicated(['chrom','start']).any()
    return q,d,first,n


def observed(d,which):
    # A single eligible position may carry measurements from one strand
    # or both. Pool existing calls within class and position, never by gene.
    totals=[];depth=[]
    for name in ALL:
        y=counts(name,0)+counts(name,1) if which=='all' else counts(name,int(which))
        z=y.sum(1,dtype='i8')
        totals.append(z[:,0]);depth.append(z[:,1])
    c=np.stack(totals,axis=1)
    n=np.stack(depth,axis=1)
    p=np.divide(100.*c,n,out=np.full(n.shape,np.nan),where=n>0)
    assert np.nanmax(p)<=100. and np.nanmin(p)>=0.
    return p,n


def external(d):
    q=d['he'][:,::2].astype(float)
    valid=d['exact']&(d['depth'][:,::2].min(1)>=3)
    values=q.reshape(len(q),2,2).mean(2)
    values[~valid,:]=np.nan
    f,n=ont(d)
    t=f[:,:,:,0].mean((1,2))
    t[~d['nano_main']]=np.nan
    return np.column_stack([values,t])


def grids(first,n,lab,z,raw,which):
    # Each comparison reuses the same genomic unit in its two genotypes.
    # SHARE means all classes used identical CGs. WINDOW requires the same
    # windows and makes missing positions explicit in the class-specific means.
    all_est=np.column_stack([lab,z,raw])
    all_use=np.isfinite(all_est)
    study=SAMPLES+PUB+ALL
    basic,bn=mean_windows(all_est,first,all_use)
    for name,classes in [('12',ALL),('7',DEEP)]:
        cols=[study.index(k) for k in SAMPLES+classes]
        avail=np.isfinite(basic[:,cols]).all(1)
        yield 'window'+name,'windows',classes,avail,basic[:,cols],bn[:,cols].min(1),n
        if which=='all':
            at_least=bn[:,cols].min(1)>=3
            yield 'window'+name+'_three','windows',classes,at_least,basic[:,cols],bn[:,cols].min(1),n
            for ext in ['he7','he79','nano']:
                # Center every class-specific estimate on the external level
                # at exactly the observed positions, adding back that window's
                # full supported external mean. This is a weighted sensitivity.
                h=z[:,PUB.index(ext)]
                take=all_use[:,cols]&np.isfinite(h[:,None])
                dif=all_est[:,cols]-h[:,None]
                m,c=mean_windows(dif,first,take)
                restored=m+basic[:,[study.index(ext)]]
                yield 'window'+name+'_'+ext,'windows',classes,c.min(1)>0,restored,c.min(1),c[:,0]
        for pub in [False,True]:
            if which!='all' and pub:continue
            cells=classes+(PUB if pub else [])
            cols=[study.index(k) for k in SAMPLES+cells]
            flag=all_use[:,cols].all(1)
            a,b=mean_windows(all_est[:,cols],first,flag[:,None].repeat(len(cols),axis=1))
            assert (b.min(1)==b.max(1)).all()
            y=b[:,0]
            for unit in ['windows','dyads']:
                yield 'shared'+name+('_external' if pub else ''),unit,cells,y>0,a,y,y
            if which=='all' and not pub:
                yield 'shared'+name+'_three','windows',cells,y>=3,a,y,y
    if which=='all':
        # Give each class its own measurable CpGs across all windows. Lab DNA
        # remains pooled over its original sites. Do not equate denominators.
        yield 'all_lab','windows',[],np.ones(len(n),bool),basic[:,:16],n,n


def membership(q,screen,analysis,choice):
    if analysis=='loss_only':eligible=q['loss'+screen].to_numpy()
    elif analysis=='tails_union':eligible=np.ones(len(q),bool)
    else:eligible=q['gain'+screen].to_numpy()
    b=q.flag_both.to_numpy().copy()
    a=q.flag_ac_loss.to_numpy().copy()
    if analysis=='confirm_marks':
        b&=(q.k4_d0.gt(0)&q.k4_d1.gt(0)&q.ring_extra_d.gt(0)).to_numpy()
        a&=(q.ac_d0.lt(0)&q.ac_d1.lt(0)&q.ac_d2.lt(0)).to_numpy()
    if analysis=='distal':eligible=eligible&q.distal.to_numpy()
    if analysis=='no_repeat':eligible=eligible&q.repeats_bp.eq(0).to_numpy()
    if choice=='separate':return eligible&b&~a,eligible&a&~b
    return eligible&b,eligible&a


def statistics(y,fields,s):
    """Return scalar features for all bootstrap rows together."""
    e,a=map(int,s)
    design,hold=pop.age_indices(e,a)
    names=['young_control','young_mutant','adult_control','adult_mutant']
    result={'screen_P12':y[:,design[:2]].mean(1),'screen_adult':y[:,design[2:]].mean(1)}
    for name,ids in zip(names,hold):
        result[name]=y[:,ids].mean(1)
    for age in ['young','adult']:
        x=y[:,hold[1 if age=='young' else 3]]-y[:,hold[0 if age=='young' else 2]]
        result[age]=x.mean(1)
        for col,sex in enumerate('FM'):result[age+'_'+sex]=x[:,col]
    result['interaction']=result['adult']-result['young']
    for g in ['control','mutant']:
        result[g+'_age']=result['adult_'+g]-result['young_'+g]
    assert len(fields)==y.shape[1]
    for k,name in enumerate(fields[16:],16):result[name]=y[:,k]
    return result


def weighted(x,sel,wt,ch):
    # Reuse a constant window/dyad set across all populations on one side.
    a=np.column_stack([np.ones(len(x)),x])
    ids=ch[sel].astype(int)
    y=(a[sel].T*wt[sel]).T
    by=np.vstack([np.bincount(ids,weights=v,minlength=19) for v in y.T]).T
    assert np.isfinite(by).all()
    np.testing.assert_allclose(by.sum(0)[1:]/by[:,0].sum(),np.average(x[sel],axis=0,weights=wt[sel]),atol=1.e-8)
    return by


def draw(matrix,by):
    product=matrix@by
    assert product[:,0].min()>0
    return product[:,1:]/product[:,[0]]


def profile_sets(which,q,first,n,lab,z,raw):
    for label,unit,classes,ok,x,count,dyads in grids(first,n,lab,z,raw,which):
        assert x.shape==(len(n),16+len(classes)) and np.isfinite(x[ok]).all()
        testing=SUPPORT if label in ['window12','window7','shared7','shared12','all_lab'] and which=='all' and unit=='windows' else ['all']
        wt=np.ones(len(q),float) if unit=='windows' else dyads.astype(float)
        for scheme in testing:
            for choice in SELECTIONS:
                if scheme!='all' and choice=='shared':continue
                panels=[membership(q,s,scheme,choice) for s in ORDER]
                yield dict(half=which,profile=label,unit=unit,restriction=scheme,design=choice),classes,ok,x,count,dyads,wt,panels


def reduce(q,settings,rng):
    groups=[];contrast=[];profile=[];skip=[];sizes=[];sums=[]
    chrom=q.chrom.str[3:].astype(int).values-1
    resamples=rng.multinomial(19,np.full(19,1./19),size=BOOT)
    matrix=np.vstack([np.ones((1,19)),np.ones((19,19))-np.eye(19),resamples])
    for tags,cells,ok,x,count,dyads,wt,panels in settings:
        arms=[];limits=[]
        for s,selection in zip(ORDER,panels):
            size=[]
            for group,mask in zip(ROWS,selection):
                f=mask&ok
                n=f.sum();size.append(n)
                sizes.append(dict(**tags,split=s,arm=group,candidates=int(mask.sum()),retained=n,
                            overlapped=int((f&selection[0]&selection[1]).sum()),n_dyads=int(dyads[f].sum()),
                            least_covered=int(count[f].sum()),chromosomes=len(np.unique(chrom[f]))))
            limits.append(size)
        if min(np.ravel(limits))<50:
            skip.append(dict(**tags,min_windows=min(np.ravel(limits)),reason='under 50 on one side'))
            continue
        for s,selection in zip(ORDER,panels):
            a,b=[weighted(x,f&ok,wt,chrom) for f in selection]
            if np.min(matrix@a[:,0])==0 or np.min(matrix@b[:,0])==0:
                raise ValueError(('empty resample',tags,s))
            aa=draw(matrix,a);bb=draw(matrix,b)
            v=statistics(aa-bb,SAMPLES+cells,s)
            u=statistics(aa[:1],SAMPLES+cells,s);w=statistics(bb[:1],SAMPLES+cells,s)
            for j,y,p in [(0,u,aa),(1,w,bb)]:
                groups.append(dict(**tags,split=s,arm=ROWS[j],**{k:m[0] for k,m in y.items()}))
                agg=a if j==0 else b
                for idx,z in enumerate(agg):
                    sums.append(dict(**tags,split=s,arm=ROWS[j],chrom=AUTO[idx],weight=z[0],
                                  **dict(zip(SAMPLES+cells,z[1:]))))
            arms.append(v)
        group={g:np.mean([a[g] for a in arms],axis=0) for g in arms[0]}
        minimum=np.min(limits,axis=0)
        standard=dict(**tags,n_both=minimum[0],n_ac=minimum[1])
        for mode,ref in [('cells',[g for g in cells if g not in PUB]),('cells_and_P12',[*[g for g in cells if g not in PUB],'young_control']),
                  ('all_measured',[*cells,'young_control'])]:
            if len(ref)<2 or (mode=='all_measured' and not set(PUB).issubset(cells)):continue
            coefs=np.stack([group[k] for k in ref])
            largest=coefs.max(0);fewest=coefs.min(0)
            span=largest-fewest
            test=-group['adult']
            for y,quantity in [(span,'range'),(test,'observed_size'),(test-span,'excess')]:
                low,hi=np.quantile(y[20:],[.025,.975])
                contrast.append(dict(**standard,evidence=mode,quantity=quantity,value=y[0],
                      low=low,high=hi,minimum_omit=y[1:20].min(),maximum_omit=y[1:20].max(),
                      hi_type=ref[coefs[:,0].argmax()],lo_type=ref[coefs[:,0].argmin()]))
        for key,y in group.items():
            low,hi=np.quantile(y[20:],[.025,.975])
            profile.append(dict(**standard,measure=key,value=y[0],low=low,high=hi,
                        minimum_omit=y[1:20].min(),maximum_omit=y[1:20].max()))
    return groups,contrast,profile,skip,sizes,sums


def main():
    q,d,first,n=prepare()
    lab=d['lab'][:,:,0].astype(float)
    z=external(d)
    if not np.isfinite(lab).all():raise ValueError('Unmeasured lab total')
    allrows=[[] for k in range(6)]
    for half in ['all','0','1']:
        raw,calls=observed(d,half)
        rows=reduce(q,profile_sets(half,q,first,n,lab,z,raw),np.random.default_rng(SEED))
        for a,b in zip(allrows,rows):a.extend(b)
        print(half,[len(v) for v in allrows],flush=True)
    saved={}
    for name,item in zip(['observed','limits','contrasts','skipped','sizes','chrom'],allrows):
        x=pd.DataFrame(item)
        write(x,TAB/f'mature_{name}.tsv.gz',float_format='%.11g')
        saved[name]=x
    x=saved['limits']
    print(x.query("half=='all' and unit=='windows' and design=='separate' and restriction=='all' and quantity=='excess'")[
       ['profile','n_both','n_ac','evidence','value','low','high','hi_type','lo_type']].round(2).to_string(index=False),flush=True)


if __name__=='__main__':main()
