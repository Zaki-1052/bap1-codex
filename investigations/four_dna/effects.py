# investigations/four_dna/effects.py
"""Pool and chromosome contrasts. All region differences use the same landmark weights."""
from functools import lru_cache
from scipy.stats import t as student
from inputs import A,ARMS,B,COLS,I,P,T,digest,np,os,pd,read,roster,save
from match import ANALYSES,HELD,TRAIN,data,expression,measurements

TESTS = dict(zip(ARMS,np.eye(4)))
TESTS.update(discordant=[0,1,-1,0],concordant=[-1,0,0,1],K=[-.5,.5,-.5,.5],
             me1=[-.5,-.5,.5,.5],interaction=[1,-1,-1,1])
OLD = dict(discordant='lowM_highK_minus_highM_lowK',concordant='high_both_minus_low_both',
           K='K_average',me1='M_average',interaction='difference_of_differences')
FORMS=['T','M','H','untyped','share_group','share_region']
NAMES=list(TESTS)
MATRIX=np.array(list(TESTS.values()))
CHR=student.ppf(.975,18)
POOL=student.ppf(.975,3)
AGE=['P12','adult','interaction','P12_ctrl','adult_ctrl']
DIRECTIONS=['f1','f2','m1','m2']


def omission(t):
    chrom=t.chrom.str.slice(3).astype(int).to_numpy()
    assert set(chrom)==set(range(1,20))
    return np.arange(20)[:,None]!=chrom[None,:]


def deletion(w,mask):
    # Omit all appearances of a given chromosome in the averaged weights.
    u=w.T[None,:,:]*mask[:,None,:]
    assert (u.sum(2)>0).all()
    return u/u.sum(2,keepdims=True)


def pack(x):
    # Last axis is the four pools within each age and genotype.
    ec,em,ac,am=np.split(x,4,axis=-1)
    return np.stack([em-ec,am-ac,(am-ac)-(em-ec),ec,ac],axis=-2)


def slopes(t,dna,w):
    # The ratio of arm means retains all sites. Regional ratios require
    # nonzero typed modification in every library and every compared region.
    typed=np.all([(v[:,:,1:].sum(axis=2)>0).all(1) for v in dna.values()],axis=0)
    mask=omission(t)
    d={}
    for band,arr in dna.items():
        out=np.empty((20,4,6,16))
        for i,mass in enumerate(w):
            # i=0 matches suffix 1 and B1, hence evaluates 2 and B2.
            ix=np.arange(1-i,16,2)
            num=deletion(mass,mask) @ arr[:,ix,:].reshape(len(arr),-1)
            u=num.reshape(20,4,len(ix),3).swapaxes(-1,-2)
            total,m,h=np.moveaxis(u,2,0)
            part=arr[typed][:,ix]
            share=100*part[:,:,2]/part[:,:,1:].sum(2)
            ratio=deletion(mass[typed],mask[:,typed])@share
            out[:,:,:,ix]=np.stack([total,m,h,total-m-h,100*h/(m+h),ratio],axis=2)
        assert np.isfinite(out).all()
        d[band]=np.einsum('ij,kjfp->kifp',MATRIX,out)
    # Each cell compares the same genomic population within each pool.
    for band in list(d)[1:]:
        d[band+'_minus_window']=d[band]-d['window']
    if 'tile' in d and 'distant_body' in d:
        d['distant_body_minus_tile']=d['distant_body']-d['tile']
    return d,typed


def intervals(mean):
    # Jackknife over 19 fixed chromosome omissions, not biological replication.
    v=mean[1:]
    hw=CHR*np.sqrt(18/19*((v-v.mean(axis=0))**2).sum(axis=0))
    return mean[0]-hw,mean[0]+hw,v.min(axis=0),v.max(axis=0)


def pool_interval(z):
    half=POOL*np.std(z,axis=-1,ddof=1)/2
    e,a=(np.var(z[...,j,:],axis=-1,ddof=1)/4 for j in [0,1])
    df=3*(e+a)**2/(e**2+a**2)
    half[...,2]=student.ppf(.975,df)*np.sqrt(e+a)
    assert np.isfinite(half).all()
    return half


def report(rows, header, maps):
    for band,vals in maps.items():
        z=pack(vals)
        means=z.mean(-1)
        lo,hi,low,high=intervals(means)
        by=z[0]
        half=pool_interval(by)
        assert np.isfinite(by).all()
        np.testing.assert_allclose(means[:,4],means[:,6]-means[:,7],atol=1e-10)
        for i,label in enumerate(NAMES):
            for j,form in enumerate(FORMS):
                for k,stage in enumerate(AGE):
                    ix=(i,j,k)
                    point=means[0][ix]
                    r=dict(**header,band=band,contrast=label,stage=stage,form=form,
                           value=point,chr_lo=lo[ix],chr_hi=hi[ix],min_drop=low[ix],max_drop=high[ix],
                           pool_lo=point-half[ix],pool_hi=point+half[ix])
                    if stage!='interaction':
                        r.update(b1=by[ix][::2].mean(),b2=by[ix][1::2].mean(),**dict(zip(DIRECTIONS,by[ix])))
                    # Suffix 1 or 2 is a P12 library label, not an early batch.
                    rows.append(r)


def previous(rows):
    baseline=read(I/'four_effects.tsv.gz')
    old=baseline[baseline.selection=='supported'].set_index(['program','scope','contrast','form','stage'])
    cols=['value','chr_lo','chr_hi','pool_lo','pool_hi']
    check=[]
    for a in rows:
        if a['method']!='published_weights':
            continue
        name=a['analysis']
        tag='main' if name=='main' else 'genes'
        key=(tag,a['band'],OLD.get(a['contrast'],a['contrast']),a['form'],a['stage'])
        src=old.loc[key]
        assert a['sites']==src.landmarks and a['typed']==src.n_with_share
        err=np.abs(np.array([a[f] for f in cols])-src[cols].to_numpy(float))
        assert np.max(err)<1e-7,(key,err)
        check.append(dict(program=tag,band=a['band'],**dict(zip(cols,err))))
    qc=pd.DataFrame(check)
    print('prior comparisons',len(check),qc.groupby(['program','band']).max().to_string(),flush=True)
    save(qc.groupby(['program','band']).max().reset_index(),'prior_check.tsv')


def published(rows):
    for panel,regions in [('main',['window','flank']),('genes',['window','flank','gene','distant_body'])]:
        for band in regions:
            t,_,dna=measurements(roster(panel),[band])
            w=t[ARMS].to_numpy()
            m,typed=slopes(t,dna,[w,w])
            report(rows,dict(analysis=panel,method='published_weights',sites=len(t),typed=typed.sum()),m)
    previous(rows)


def result_weights(case,model,t,policy='all'):
    path=T/f'{case}_{model}_weights.parquet'
    x=pd.read_parquet(path,use_threads=False)
    rows=x[x.policy==policy]
    out=[]
    for j in [1,2]:
        h=rows[rows.train==(j if model!='original' else 1)].set_index('landmark')
        assert h.index.is_unique and len(h)==len(t)
        w=h.loc[t.landmark,ARMS].to_numpy()
        np.testing.assert_allclose(w.sum(0),1.,atol=1e-10)
        out.append(w)
    return np.stack(out)


def reveal(rows,t,w,dna,header):
    # Check both fitted and held-out control differences against the untouched
    # library data. Calculate distributional discrepancies on the held controls.
    for i,weight in enumerate(w):
        coef=(weight/weight.sum(0))@MATRIX.T
        for band,v in dna.items():
            for age,first in [('P12',0),('adult',8)]:
                for role,pick in [('fit',i),('test',1-i)]:
                    x=v[:,first+pick:first+4:2,:].mean(axis=1)
                    q=coef.T@x
                    if header['method']!='frozen' and role=='fit':
                        assert np.ptp(q[:4,[0,2]],axis=0).max()<1e-7
                    order=x.argsort(axis=0)
                    for j,form in enumerate('TMH'):
                        last=np.r_[np.diff(x[order[:,j],j])>0,True]
                        for k in [4,5]:
                            rows.append(dict(**header,train=i+1,band=band,stage=age,form=form,role=role,
                                       contrast=NAMES[k],delta=q[k,j],smd=q[k,j]/x[:,j].std(),
                                       max_cdf_gap=np.abs(coef[order[:,j],k].cumsum()[last]).max()))


@lru_cache(maxsize=1)
def rna():
    t=roster('genes')
    return pd.Index(t.landmark),expression(t)


def check_rna(t,w,header,rows):
    names,expr=rna()
    ix=names.get_indexer(t.landmark)
    assert ix.min()>=0
    score=expr[ix]
    # The four held RNA controls and four mutants have three age/sex strata,
    # with the two male P50 samples per genotype in one stratum (df=4).
    y=score[:,:,HELD]
    z=np.einsum('ij,kjn,nab->kiab',MATRIX,deletion(w.mean(0),omission(t)),y,optimize=True)
    change=z[:,:,1]-z[:,:,0]
    points=change.mean(-1)
    lo,hi,_,_=intervals(points)
    # Score conditional residuals using the actual full-block design.
    cells=np.kron(np.ones((2,1)),np.eye(3)[[0,1,2,2]])
    design=np.column_stack([cells,np.repeat([0.,1.],4)])
    response=z[0].reshape(len(TESTS),8).T
    coeff=np.linalg.lstsq(design,response,rcond=None)[0]
    np.testing.assert_allclose(coeff[-1],points[0],atol=1e-10)
    residual=response-design@coeff
    hw=student.ppf(.975,4)*np.sqrt((residual**2).sum(0)/4*np.linalg.inv(design.T@design)[-1,-1])
    for j,lab in enumerate(NAMES):
        val=points[0,j]
        rows.append(dict(**header,contrast=lab,estimate=val,chr_lo=lo[j],chr_hi=hi[j],
                         lib_lo=val-hw[j],lib_hi=val+hw[j],
                         **dict(zip(['r3','r5','r6','r7'],change[0,j]))))
    if header['analysis']=='genes' and header['method']=='frozen':
        old=read(I/'four_rna_check.tsv')
        wanted=old[(old.roster=='held_adult')&(old.age=='adult')].set_index('contrast')
        for row in rows[-len(TESTS):]:
            key=OLD.get(row['contrast'],row['contrast'])
            np.testing.assert_allclose(wanted.loc[key,['value','lo','hi']].to_numpy(float),
                        [row['estimate'],row['lib_lo'],row['lib_hi']],atol=1e-8)


def sensitivity(case,t,dna,w):
    yield 'no_S8',t,dna,result_weights(case,'dna',t,'no_S8')
    tile=pd.read_parquet(T/'tile.parquet',use_threads=False).set_index('landmark').loc[t.landmark]
    for choice,ok in [('n20',t.filter(regex='^n_').min(axis=1)>=20),
                      ('isolated',tile.isolated)]:
        a=ok.to_numpy()
        if a.sum()==len(a):
            continue
        yield choice,t[a],{k:v[a] for k,v in dna.items()},w[:,a]
    if 'tile' in dna:
        x=data(t,'flank')
        ok=x.n.notna().to_numpy()
        new={k:v[ok] for k,v in dna.items() if k!='tile'}
        new['flank']=x.loc[ok,COLS].to_numpy().reshape(-1,16,3)
        yield 'flank',t[ok].assign(n_flank=x.loc[ok,'n'].to_numpy()),new,w[:,ok]


def supports(t,dna,w,header,rows):
    for j,v in enumerate(w):
        a=v/v.sum(0)
        for k,arm in enumerate(ARMS):
            rows.append(dict(**header,train=j+1,arm=arm,mass=v[:,k].sum(),positive=(v[:,k]>0).sum(),
                             ess=1./(a[:,k]@a[:,k]),max_weight=a[:,k].max(),
                             **{key:int(t['n_'+key].sum()) for key in dna}))


def evaluate(case,rows,pools,balance,rnas,support):
    libs=read(A/'libraries.tsv').sample_id
    panel,regions,models=ANALYSES[case]
    t,_,dna=measurements(roster(panel),regions)
    ref=t[ARMS].to_numpy()
    methods={'frozen':np.stack([ref,ref])}
    for model in models:
        if model!='original':
            methods[model]=result_weights(case,model,t)
    out={}
    for method,w in methods.items():
        vals,typed=slopes(t,dna,w)
        header=dict(analysis=case,method=method,sites=len(t),typed=typed.sum())
        report(rows,header,vals)
        reveal(balance,t,w,dna,header)
        supports(t,dna,w,header,support)
        out[method]=vals
        if panel=='genes':
            check_rna(t,w,header,rnas)
        for band in regions:
            for i,arm in enumerate(ARMS):
                for j,sample in enumerate(libs):
                    pools.append(dict(**header,band=band,arm=arm,sample=sample,offset=j,
                                      **dict(zip(FORMS,vals[band][0,i,:,j]))))
    for label,v in out.items():
        if label=='frozen':
            continue
        ref='frozen' if label=='dna' else ('tri' if label=='rna' else 'dna')
        change={k:v[k]-out[ref][k] for k in v}
        report(rows,dict(header,method=label+'_minus_'+ref),change)
    for spec,u,a,v in sensitivity(case,t,dna,methods['dna']):
        m,typed=slopes(u,a,v)
        header=dict(analysis=case,method=spec,sites=len(u),typed=typed.sum())
        report(rows,header,m)
        supports(u,a,v,header,support)


if __name__=='__main__':
    rows=[]; pools=[]; balance=[]; rnas=[]; support=[]
    published(rows)
    for case in os.environ.get('CASES',' '.join(ANALYSES)).split():
        evaluate(case,rows,pools,balance,rnas,support)
        print('processed',case,len(rows),flush=True)
    save(rows,'effects.tsv.gz')
    save(balance,'control_check.tsv')
    save(rnas,'rna.tsv')
    save(support,'support.tsv')
    save(pools,'pools.tsv.gz')
    print('wrote effects',digest(T/'effects.tsv.gz'),flush=True)
