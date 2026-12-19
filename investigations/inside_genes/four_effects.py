# investigations/inside_genes/four_effects.py
"""DNA by four balanced histone groups, at the summit and across genes."""
from four_regions import *
from effects import AGE,dispersion

MEASURES=['T','M','H','untyped','share_group','share_region']
DESIGNS=['main','genes','control_A','control_B']
PAD=student.ppf(.975,18)
NAMES=list(TESTS)
C=np.array(list(TESTS.values()))
K36=NAMES.index('K_average')
ME1=NAMES.index('M_average')
DIFF=NAMES.index(FOCAL)
np.testing.assert_allclose(C[DIFF],C[K36]-C[ME1])


def assignments():
    for row in read(TAB/'four_sources.tsv').itertuples():
        assert hash_file(R/row.file)==row.sha256
    x=read(POLY/'methyl_keys_main.tsv')
    indices=x[['landmark','chrom','center']].copy()
    point=indices.assign(start=x.center,end=x.center+1)
    epi=L/'workdir/Func_annotation_v2/subtracted_bedfiles/consensus/Epi'
    source=epi/'K27ac_ctrl.bed'
    k=epi/'K27me3_ctrl.bed'
    ub=read(OUT/'ub.tsv.gz').iloc[x.landmark.str[3:].astype(int)].reset_index(drop=True)
    assert overlap_mask(point,bed(source)).all() and not overlap_mask(point,bed(k)).any()
    assert np.array_equal(x.center,ub.center)
    for lab,f in [('source',source),('no_me3',k),('alt_ac',M/'peaks/intersect/P60_K27ac_ctrl_intersect.bed')]:
        print(lab,f,hash_file(f),flush=True)
    # Build positional alternatives without a significance or DNA-effect threshold.
    test=indices.assign(start=x.start,end=x.end)
    no_neighbor=np.zeros(len(x),bool)
    for c,i in test.groupby('chrom').indices.items():
        a,b=test.start.to_numpy()[i],test.end.to_numpy()[i]
        no_neighbor[i]=np.sort(a).searchsorted(b)-np.sort(b).searchsorted(a,side='right')==1
    idx=indices.assign(alt_ac=ub.peak_ctrl_ac,isolated=no_neighbor,far=ub.tss_dist>2000)
    sets={}
    for tag in DESIGNS:
        g=read(POLY/('methyl_keys_'+('genes' if tag=='genes' else 'main')+'.tsv'))
        cfg=read(POLY/f'methyl_disjoint_{tag}_weights.tsv.gz')
        prior=cfg[cfg.split.eq(-1)].set_index('landmark')
        assert len(prior)==len(g) and prior.used.eq(288).all()
        w=prior.loc[g.landmark,ARMS].to_numpy(float)
        if tag in ['main','genes']:np.testing.assert_allclose(w,g[ARMS].to_numpy(),atol=1e-12)
        assert np.all(w>=0) and np.allclose(w.sum(0),1.,atol=1e-9)
        positions=idx.set_index('landmark').loc[g.landmark].reset_index()
        assert positions.chrom.equals(g.chrom) and positions.center.equals(g.center)
        other=[]
        for split in range(8):
            a=cfg[cfg.split==split].set_index('landmark').loc[g.landmark]
            assert a.used.eq(36).all()
            other.append(a[ARMS].values)
        np.testing.assert_allclose(w,np.mean(other,0),atol=1.e-12)
        sets[tag]=positions,w,other
        print(tag,'members',len(g),'alt ac',positions.alt_ac.sum(),'isolated',positions.isolated.sum(),flush=True)
    write(idx,TAB/'four_alternatives.tsv.gz')
    return sets


def variants(d,tag,x):
    mask=x.landmark.isin(d.landmark).values
    q=d.set_index('landmark').reindex(x.landmark).reset_index()
    assert np.array_equal(q.chrom[mask],x.chrom[mask])
    ok=mask&(q.n.to_numpy()>0)
    clean=~(q[['gap','artifact','cre']].fillna(1).astype(int).to_numpy().any(axis=1))
    if tag!='window' and tag not in AUX:
        ok&=clean
    yield 'supported',ok,q
    if tag=='window':
        assert clean.all()
        for v in ['alt_ac','isolated','far']:
            yield v,ok&x[v].to_numpy(),q
        yield 'depth20',ok&(q.n.to_numpy()>=20),q
        yield 'other_peak',ok&~x.alt_ac.to_numpy(),q


def observations(v):
    d=v[LAB_FIELDS].values.reshape(len(v),16,3)
    assert np.isfinite(d).all() and d.min()>=0.
    total,m,h=np.moveaxis(d,2,0)
    num=m+h
    portion=np.divide(100*h,num,where=num>0,out=np.full_like(m,np.nan))
    return np.concatenate([d,(total-m-h)[:,:,None],portion[:,:,None]],axis=-1)


def regions(v):
    # 16 library means raw and leave-one-chromosome-out. Mean per-gene
    # H fraction is undefined without typed measurements, so also compute
    # the ratio of means over all regions. Each mass sums to one per arm.
    t=v.reshape(*v.shape[:-2],4,4,-1)
    early,early_mut,adult,adult_mut=np.moveaxis(t,-3,0)
    return np.stack([early_mut-early,adult_mut-adult,adult_mut-adult-early_mut+early,
             adult-early,adult_mut-early_mut,early,adult,early_mut,adult_mut],axis=-3)


def estimates(w,library,chrnum):
    # One site may enter more than one group, depending on which
    # assignment nominated the histone contrast. Omit it from all groups
    # together. Never sum repeated assignments as independent observations.
    keep=np.vstack([np.ones(len(w)),chrnum[None,:]!=np.arange(19)[:,None]]).astype(float)
    ok=np.isfinite(library).all(axis=(1,2))
    assert np.isfinite(library[:,:,:4]).all()
    array=[]
    for m,z in [(w,library[:,:,:4]),(w*ok[:,None],np.nan_to_num(library[:,:,-1:]))]:
        obs=keep[:,:,None]*m[None,:,:]
        denom=obs.sum(axis=1)
        assert denom.min()>0
        terms=obs.transpose(0,2,1)/denom[:,:,None]
        array.append((terms@z.reshape(len(z),-1)).reshape(20,4,16,-1))
    v=array[0]
    ratio=100*v[:,:,:,2]/(v[:,:,:,1]+v[:,:,:,2])
    units=np.concatenate([v,ratio[:,:,:,None],array[1]],axis=-1)
    assert units.shape==(20,4,16,len(MEASURES)) and np.isfinite(units).all()
    vals=np.einsum('ja,kasf->kjsf',C,units,optimize=True)
    np.testing.assert_allclose(vals[:,DIFF],vals[:,K36]-vals[:,ME1],atol=1.e-9)
    b=regions(vals)
    assert b.shape==(20,len(C),len(AGE),4,len(MEASURES))
    return b,vals[0],ok


def one(tag,scope,spec,v,x,w,rotations):
    weights=w
    state=observations(v)
    ch=pd.Categorical(x.chrom,categories=AUTO).codes
    assert min(ch)>=0 and x.landmark.equals(v.landmark)
    z,raw,has_share=estimates(weights,state,ch)
    visible=z[0].mean(axis=2)
    if spec=='supported' and scope=='window':
        assert np.isfinite(state[:,:,:4]).all()
        # Compare the linear contrast to direct summation of all eight
        # H3K27me1 selections. Interpret repeats as sensitivity only.
        d=regions(state).mean(axis=2)
        def by_rotation(a):
            # Exclude a landmark from the ratio only if any of 16
            # libraries has no assigned modification in the region.
            v=a[has_share]
            raw=np.einsum('ij,itm->jtm',a/a.sum(0),d[:,:,:4])
            share=np.einsum('ij,itm->jtm',v/v.sum(0),d[has_share,:,4:])
            return np.concatenate([raw,share],axis=-1)
        groups=np.stack([by_rotation(a) for a in rotations])
        beta=np.einsum('ja,kats->kjts',C,groups)
        if len(x)==(760 if tag=='genes' else 4752):
            np.testing.assert_allclose(beta.mean(0)[:,:,:4],visible[:,:,:4],atol=1e-8)
            # With different eligible weights by rotation a normalized
            # mean of weights differs from a mean of normalized weights.
            np.testing.assert_allclose(np.einsum('ja,ats->jts',C,by_rotation(w)),
                                       visible[:,:,[0,1,2,3,5]],atol=1e-8)
        tab=[]
        for j,name in enumerate(NAMES):
            for k,form in enumerate(['T','M','H','untyped','share_region']):
                for age,idx in [('adult',1),('P12',0),('interaction',2)]:
                    for i in range(8):
                        tab.append(dict(program=tag,scope=scope,split=i,contrast=name,form=form,stage=age,
                                        value=beta[i,j,idx,k]))
        return_alt=tab
    else:return_alt=[]
    # Library sensitivity respects the cross-sectional structure of age.
    q=np.moveaxis(z[0],2,1) # contrast, pairs, age, form
    bars=[]
    for j in range(len(C)):
        a=np.moveaxis(q[j],1,0)
        r=[dispersion(a[0]),dispersion(a[1]),dispersion((a[0],a[1])),
           dispersion((a[5],a[6])),dispersion((a[7],a[8]))]
        r+=[dispersion(t) for t in a[5:]]
        bars.append(np.stack(r))
    se=np.stack(bars)
    lo=z[1:].mean(axis=3)
    hw=PAD*np.sqrt(18/19*((lo-lo.mean(0))**2).sum(0))
    assert np.isfinite(hw).all() and np.isfinite(se).all()
    prefix=dict(program=tag,scope=scope,selection=spec,landmarks=len(v),n_with_share=int(has_share.sum()),
        mass_min=w.sum(0).min(),mass_max=w.sum(0).max(),min_ess=np.min(w.sum(0)**2/(w*w).sum(0)),
        observation_sum=int(v.n.sum()))
    settings=[];evidence=[]
    for j,key in enumerate(ARMS):
        for nm,sel in [('all',np.ones(len(v),bool)),('share',has_share)]:
            mass=w[sel,j];h=mass/mass.sum()
            settings.append(dict(**prefix,arm=key,mass=mass.sum(),mode=nm,eligible=len(mass),
                                 positive_weights=int((mass>0).sum()),ess=1./(h@h),max_weight=h.max(),
                                 dyads=h@v.n.to_numpy()[sel]))
    for j,key in enumerate(NAMES):
        for k,state_name in enumerate(AGE):
            for i,form in enumerate(MEASURES):
                point=visible[j,k,i]
                part=dict(**prefix,contrast=key,stage=state_name,form=form,value=point,
                    chr_lo=point-hw[j,k,i],chr_hi=point+hw[j,k,i],pool_lo=point-se[j,k,i],pool_hi=point+se[j,k,i])
                if k in [0,1]:
                    by=z[0,j,k,:,i]
                    part.update(f1=by[0],f2=by[1],m1=by[2],m2=by[3],b1=by[::2].mean(),b2=by[1::2].mean())
                evidence.append(part)
    saved=[]
    if spec=='supported':
        for j,name in enumerate(ARMS):
            for s,sample in enumerate(POOL):
                saved.append(dict(program=tag,scope=scope,arm=name,sample_id=sample,offset=s,
                              **dict(zip(MEASURES,raw[j,s]))))
    return evidence,settings,saved,return_alt


def main():
    base=assignments()
    d=pd.read_parquet(TAB/'four_dna.parquet',use_threads=False)
    result=[];diagnostic=[];pools=[];sub=[]
    for label,(x,w,alt) in base.items():
        tasks=['window'] if label.startswith('control_') else PRIMARY+AUX
        for scope in tasks:
            if scope in ['gene','promoter','distant_body'] and label!='genes':continue
            for method,ok,q in variants(d[d.scope==scope],scope,x):
                if label.startswith('control_') and method!='supported':continue
                y=one(label,scope,method,q[ok].reset_index(drop=True),x[ok].reset_index(drop=True),
                      w[ok],[a[ok] for a in alt])
                for to,rows in zip([result,diagnostic,pools,sub],y):to.extend(rows)
    tab=pd.DataFrame(result)
    write(tab,TAB/'four_effects.tsv.gz',float_format='%.10g')
    write(pd.DataFrame(diagnostic),TAB/'four_support.tsv',float_format='%.10g')
    write(pd.DataFrame(pools),TAB/'four_pools.tsv.gz',float_format='%.10g')
    write(pd.DataFrame(sub),TAB/'four_disjoint.tsv.gz',float_format='%.10g')
    z=tab[(tab.contrast==FOCAL)&tab.selection.eq('supported')&tab.stage.eq('adult')&tab.form.ne('untyped')]
    print(z.pivot(index=['program','scope','landmarks','n_with_share'],columns='form',values='value').round(4).to_string())
    p=tab[(tab.program=='genes')&(tab.selection=='supported')&(tab.stage=='adult')&
        (tab.contrast.isin([FOCAL,'M_average','K_average']))&tab.scope.isin(['window','gene','distant_body'])]
    print(p[['scope','contrast','form','value','chr_lo','chr_hi','pool_lo','pool_hi','b1','b2']].round(4).to_string(index=False))


if __name__=='__main__':main()
