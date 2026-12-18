# investigations/acquisition/reach.py
"""How much of the developmental difference occurs at sites with gains in chromatin signals?"""
from trajectory import *
from readouts import libraries
import pyarrow.parquet as pq

EXPOSURES=['k4','ring','ring_extra','atac','ac','ac12','k27','k27_12']
DIRECTIONS=['gain20','loss20','early30','adult30','stable','all']
MAIN_LABELS=['all','k4','ring','both','k4_alone','ring_alone','neither','atac','k4_atac','all_three',
             'k4_no_atac','ring_no_atac','atac_alone','early_ac','k27','ac','ac_loss']
PRIMARY_VARIANTS=['main','TMM','q30','strict','repeat','focal','mid','loose','upper','reads','k4extra']


def locations(c,keys=('base',),include_cov=False):
    fields=columns()+['gc']
    if include_cov:fields+=[f'cov{j}' for j in range(16)]
    x=load(c,fields).query('clean and wide and n>=5').reset_index(drop=True)
    fields=['chrom','start']
    result=[x]
    p=KEEP/'tiles'/f'{c}_annotations.parquet'
    q=read(TAB/'annotation_qc.tsv').query('chrom==@c')
    assert hash_file(p)==q.sha256.dropna().item()
    b=pd.read_parquet(p,use_threads=False).set_index('start')
    a=b.loc[x.start].reset_index()
    assert np.array_equal(a.chrom,x.chrom) and np.array_equal(a.start,x.start)
    result.append(a.drop(columns=fields))
    for key in keys:
        path=KEEP/'tiles'/f'{c}_{key}.parquet'
        r=read(TAB/f'profiles_{key}.tsv').query('chrom==@c')
        assert hash_file(path)==r.sha256.item()
        t=pd.read_parquet(path,use_threads=False)
        assert t[fields].equals(x[fields])
        result.append(t.drop(columns=fields))
    out=pd.concat(result,axis=1)
    assert out.columns.is_unique
    out['distal']=(out.any_tss>2000)&(out.island>2000)&(out.island_unmasked>2000)
    return out


def mark_increase(x,key,method='main'):
    depth=x[key+'_pool'].to_numpy()
    z=x[key+'_d'].to_numpy()
    main=(depth>=10)&(z>.5)
    if method=='main':return main
    if method in ['TMM','q30']:return (depth>=10)&(x[key+'_'+method].to_numpy()>.5)
    if method=='strict':return main&x[key+'_strict'].to_numpy()
    if method=='repeat':
        if key=='k4':return main&(x.k4_d0.values>0)&(x.k4_d1.values>0)
        if key=='ring':return main&(x.ring_extra_d.values>0)
        raise ValueError(key)
    if method=='focal':return main&(z>x[key+'_df'].to_numpy()+.25)
    if method=='loose':return z>0
    if method=='reads':return (depth>=30)&(z>.5)
    if method=='mid':return (depth>=10)&(z>.25)
    if method=='upper':return (depth>=10)&(z>1)
    if method=='k4extra':return (depth>=10)&(x.k4_extra.values>.5) if key=='k4' else main
    raise ValueError(method)


def contrast_sets(x):
    allsites=np.ones(len(x),bool)
    a=mark_increase(x,'atac')
    for method in PRIMARY_VARIANTS:
        k=mark_increase(x,'k4',method)
        r=mark_increase(x,'ring',method)
        series=[allsites,k,r,k&r,k&~r,~k&r,~k&~r]
        if method=='main':
            series.extend([a,k&a,k&r&a,k&~a,r&~a,a&~k&~r,mark_increase(x,'ac12'),mark_increase(x,'k27'),
                           mark_increase(x,'ac'),(x.ac_d.to_numpy()<-.5)&(x.ac_pool.to_numpy()>=10)])
            assert len(series)==len(MAIN_LABELS)
        masks=dict(zip(MAIN_LABELS,series))
        assert (sum(masks[v].astype(int) for v in ['both','k4_alone','ring_alone','neither'])==1).all()
        yield method,masks
    cover={'no_ring':~x.ring_tested,'no_ub_ring':~x.ring_tested&~x.ub_tested,'no_differential_gain':~x.ub_gain&~x.ring_gain,
           'ring_gain':x.ring_gain,'ub_gain':x.ub_gain,'distal':x.distal,
           'distal_no_ring':x.distal&~x.ring_tested,'island':x.island<=500,'near_tss':x.any_tss<=500,
           'visible':x.visible.eq(500),'hidden':x.visible.lt(250),'detected':x.k4_pool.ge(10)&x.ring_pool.ge(10),
           'atac_up':pd.Series(a),'atac_other':pd.Series(~a)}
    k=mark_increase(x,'k4');r=mark_increase(x,'ring')
    for key,ok in cover.items():
        yield key,{name:t&ok.to_numpy() for name,t in zip(MAIN_LABELS,[allsites,k,r,k&r,k&~r,~k&r,~k&~r])}


def ages(x,z,e,a):
    y=z.screen.to_numpy()
    state=x[f's30_{e}{a}'].to_numpy()
    return {'gain20':y>=20,'loss20':y<=-20,'early30':state==1,'adult30':state==2,
            'stable':np.abs(y)<=5,'all':np.ones(len(x),bool)}


def features(x,z):
    lst=['screen','total_P12_ctrl','total_adult_ctrl','total_normal','total_mut_age','total_P12','total_adult',
         'total_interaction','mc_adult','hmc_adult','adult_down5','adult_up5','interaction_down5','interaction_up5',
         'adult_trunc_loss','int_trunc_loss','int_trunc_gain','adult_F','adult_M']
    v=z[lst].copy()
    for name in EXPOSURES:
        v[name+'_c']=x[name+'_c']
        v[name+'_d']=x[name+'_d']
        v[name+'_flank']=x[name+'_d']-x[name+'_df']
    for name in ['distal','ub_gain','ring_gain','atac_gain','atac_loss','visible','nref']:
        v[name]=x[name].astype('f8')
    return v


def single(x,c,e,a,groups):
    z=values(x,e,a)
    ref=ages(x,z,e,a)
    q=features(x,z)
    y=q.to_numpy(float)
    assert np.isfinite(y).all()
    n=x.n.values
    collect=[]
    for key,masks in groups:
        for direction,age in ref.items():
            if direction in ['all','stable','adult30'] and key not in ['main','distal','detected','repeat']:continue
            for mark,sel in masks.items():
                if key!='main' and mark=='all' and key in PRIMARY_VARIANTS:continue
                if direction=='all' and key in PRIMARY_VARIANTS and key!='main':continue
                loc=np.flatnonzero(sel&age)
                if not len(loc):continue
                data=dict(chrom=c,early=e,late=a,model=key,group=direction,signal=mark,tiles=len(loc),dyads=int(n[loc].sum()))
                collect.append({**data,**dict(zip(q,y[loc].sum(0)))})
    return collect,list(q)


def analyze():
    rows=[]
    for c in AUTO:
        t=monotonic()
        x=locations(c)
        masks=list(contrast_sets(x))
        for e,a in FOLDS:
            part,names=single(x,c,e,a,masks)
            rows.extend(part)
        print(c,len(rows),round(monotonic()-t,2),flush=True)
    table=pd.DataFrame(rows)
    write(table,TAB/'reach_chrom.tsv.gz',float_format='%.10g')
    return table,names


def group_summary(d,names):
    lookup={};counts={};byfold=[]
    keys=['model','group','signal']
    for key,x in d.groupby(keys,sort=False):
        records=[];support=[]
        for (e,a),z in x.groupby(['early','late']):
            q=z.set_index('chrom').reindex(AUTO,fill_value=0)
            n=jack_sum(q[['tiles','dyads']].to_numpy())
            y=jack_sum(q[names].to_numpy())
            v=np.divide(y,n[:,[0]],out=np.full(y.shape,np.nan),where=n[:,[0]]>0)
            results=dict(zip(names,v[0]))
            for name in ['adult_down5','adult_up5','interaction_down5','interaction_up5']:
                results['n_'+name]=int(round(v[0,names.index(name)]*n[0,0]))
            byfold.append(dict(**dict(zip(keys,key)),early=e,late=a,n_chr=len(z),n=n[0,0],dyads=n[0,1],**results))
            records.append(v)
            support.append(n[:,0])
        if len(records)==4:
            lookup[key]=np.stack(records)
            counts[key]=np.stack(support)
    write(pd.DataFrame(byfold),TAB/'reach_splits.tsv.gz',float_format='%.10g')
    output=[];differences=[]
    for key,values0 in lookup.items():
        model,group,signal=key
        ref=lookup['main',group,'all']
        frac=counts[key]/counts['main',group,'all']
        summary={'tile_fraction':frac}
        for measure in ['total_adult','total_interaction','adult_down5','adult_up5','int_trunc_loss','int_trunc_gain']:
            i=names.index(measure)
            summary[measure+'_contribution']=frac*values0[:,:,i]
            den=ref[:,:,i]
            if np.abs(den).min()>.005 and (np.sign(den)==np.sign(den[0,0])).all():
                summary[measure+'_fraction']=summary[measure+'_contribution']/den
        vals=np.concatenate([values0,np.stack(list(summary.values()),axis=-1)],axis=-1)
        h=counts[key][:,0]
        q=dict(**dict(zip(keys,key)),n_min=h.min(),n_max=h.max())
        output.extend(record(q,None,names+list(summary),vals))
        for g,p in [('both','neither'),('both','k4_alone'),('both','ring_alone'),
                    ('k4_alone','neither'),('ring_alone','neither'),('k4','ring')]:
            refkey=(model,group,p)
            if signal==g and refkey in lookup:
                val0=values0-lookup[refkey]
                differences.extend(record(dict(**q,comparison=p),None,names,val0))
    t=pd.DataFrame(output)
    write(t,TAB/'reach.tsv.gz',float_format='%.9g')
    write(pd.DataFrame(differences),TAB/'reach_differences.tsv.gz',float_format='%.9g')
    view=t.query("group=='gain20' and model in ['main','repeat','strict','distal','no_ring','no_ub_ring'] and "
                 "signal in ['all','k4_alone','ring_alone','both','neither','k4','ring','all_three','atac'] and "
                 "measure in ['total_normal','total_adult','total_P12','total_interaction','adult_down5',"
                 "'total_interaction_fraction','tile_fraction','k4_d','atac_d','ring_extra_d']")
    print(view.pivot(index=['model','signal','n_min','n_max'],columns='measure',values='value').round(3).to_string())


if __name__=='__main__':group_summary(*analyze())
