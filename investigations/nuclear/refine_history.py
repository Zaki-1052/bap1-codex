# investigations/nuclear/refine_history.py
"""Separate normal ChIP windows, reference granule accessibility and signal strength on common regions."""
from history import *
from scipy.optimize import minimize
from scipy.special import expit
import pysam

LV=W/'retained/lineage'
POOL_TYPES=['prog','diff','mature','other']


def lineage(x):
    q=pd.read_parquet(LV/'loci/anchors.parquet',use_threads=False).loc[x.source_index]
    assert np.array_equal(x.chrom,q.chrom) and np.array_equal(x.center,q.center)
    y=read(LV/'samples.tsv')
    data=np.memmap(LV/'counts.i4',dtype='<i4',mode='r',shape=(len(y),261642))
    assert np.array_equal(data.sum(axis=1),y.access_counts)
    z={}
    records=[]
    for (age,sex),m in y[y.Dev_stage.isin(['P07','P14','P63'])].groupby(['Dev_stage','Sex']):
        assert m.Lib.nunique()==1
        endpoint='P4P7' if age=='P07' else age
        label=np.select([m.Cell_type.eq('GC_mature_'+endpoint),m.Cell_type.eq('GC_diff_'+endpoint),
                         m.Cell_type.eq('GCP_postnatal'),m.Cell_type.str.startswith(('GC_','GCP_'))],
                        ['mature','diff','prog','other_age_label'],default='other')
        m=m.assign(classification=label)
        omit=m.classification.eq('other_age_label')
        print(age,sex,'outside same age GC labels',m.loc[omit,'n'].sum(),flush=True)
        m=m[~m.Cell_type.isin(['Low_quality','Doublet','Apoptotic_GCs'])&~omit]
        for k,v in m.groupby('classification'):
            name=age+'_'+sex+'_'+k
            count=data[v.index].sum(axis=0)
            assert count.sum()==v.access_counts.sum()
            z[name]=count[q.order]*1.e6/count.sum()
            records.append(dict(profile=name,lib=v.Lib.unique()[0],nuclei=v.n.sum(),counts=int(count.sum()),
                                classes=','.join(sorted(v.Cell_type))))
    write(pd.DataFrame(records),TAB/'history_access_sources.tsv')
    d=pd.DataFrame(z)
    for age in ['P07','P14','P63']:
        for k in POOL_TYPES:
            tags=[f'{age}_{s}_{k}' for s in ['F','M']]
            if set(tags)<=set(d.columns):d[age+'_'+k]=d[tags].mean(axis=1)
    merged=pd.read_parquet(LV/'gc_cpm.parquet').loc[x.source_index]
    for age,label in [('P07','GC_mature_P4P7'),('P14','GC_mature_P14'),('P63','GC_mature_P63')]:
        for sex in ['F','M']:
            lib=y[(y.Sex==sex)&(y.Cell_type==label)&(y.Dev_stage==age)].Lib.item()
            np.testing.assert_allclose(merged[lib+':'+label],d[age+'_'+sex+'_mature'])
    return d


def properties(x):
    y=x.copy()
    positions=read(R/'investigations/lineage/results/distance_check.tsv.gz').loc[x.source_index]
    assert np.array_equal(positions.center,y.center) and positions.strict.all()
    y['distance']=np.log2(positions.distance_all.to_numpy())
    y['GC']=np.nan
    y['nCG']=np.nan
    y['base4']=np.log2(x.d4+.05)
    y['base8']=np.log2(x.d8+.05)
    y['base14']=np.log2(x.d14+.05)
    y['raw7']=np.log2(x.Frank_P7+.1)
    y['raw60']=np.log2(x.Frank_P60+.1)
    with pysam.FastaFile(str(FA)) as db:
        for chrom,idx in y.groupby('chrom').indices.items():
            arr=np.frombuffer(db.fetch(chrom).upper().encode(),np.uint8)
            a=y.center.to_numpy()[idx]-500
            b=a+1001
            for key,v in [('GC',(arr==67)|(arr==71)),('nCG',np.r_[(arr[:-1]==67)&(arr[1:]==71),False])]:
                p=np.cumsum(np.r_[0,v],dtype='i4')
                y.loc[idx,key]=p[b]-p[a]
    y['nCG']=np.log2(y.nCG+1)
    assert y[['GC','nCG']].notna().all().all()
    return y


def overlap(x,chosen):
    # Penalization is only numerical. Verify balance rather than assuming convergence suffices.
    w=x.to_numpy(float)
    assert np.isfinite(w).all()
    v=(w-w.mean(axis=0))/w.std(axis=0)
    z=np.column_stack([np.ones(len(v)),v,v**2])
    target=chosen.astype(float)
    def joint(coef):
        r=z@coef
        chance=expit(r)
        return np.logaddexp(0,r).sum()-r@target+1.e-5*(coef@coef),z.T@(chance-target)+2.e-5*coef
    result=minimize(joint,np.zeros(z.shape[1]),jac=True,method='L-BFGS-B',
                    options=dict(ftol=1.e-13,gtol=1.e-8,maxiter=1000))
    if not result.success:raise ValueError(result.message)
    p=expit(z@result.x)
    a=(1-p)*target
    b=p*(1-target)
    a/=a.sum();b/=b.sum()
    deviation=np.max(abs((a-b)@z))
    if deviation>.001 or min(1/(a@a),1/(b@b))<70:raise ValueError(('weak balance',deviation,1/(a@a),1/(b@b)))
    return a,b,deviation


def options(target):
    other=['base4','base8','base14'] if target=='Frank' else ['raw7','base8','raw60']
    conditions=other+[target+'_strength']
    seq=conditions+['distance','nCG','GC']
    laas=seq+['Laas','Laas_strength','Laas_input']
    gc=['P07_prog','P07_diff','P07_mature','P14_diff','P14_mature','P63_mature']
    bg=['P07_other','P14_other','P63_other']
    return {'raw':[],'opposite':other,'endpoint_strength':conditions,'sequence':seq,'third_chromatin':laas,
            'GC_states':laas+gc,'other_cells':laas+bg,'all_measured':laas+gc+bg,
            'GC_age_only':laas+['P07_mature','P14_mature','P63_mature']}


def measure_weighted(a,b,signal,dna,indices):
    levels=ORDER[ORDER.mark.isin(RETAIN)]
    use=levels.index
    s=signal[indices][:,use]
    ac=a@s;bc=b@s
    assert ac.min()>0 and bc.min()>0
    p=levels[['mark','stage','track','condition','batch']].copy()
    l=np.log2(ac/bc)
    z=[p.assign(contrast=l,method='ratio',label='chromatin',high_mean=ac,low_mean=bc),
       p.assign(contrast=(a-b)@np.log2(s+.25),method='average_log',label='chromatin',high_mean=ac,low_mean=bc)]
    for j,key in enumerate(CT):
        t=META[['stage','sample_id','condition','batch']].rename(columns={'sample_id':'track'}).copy()
        t['condition']=t.condition.map({'control':'ctrl','mutant':'mut'})
        t['batch']=SEX
        t['high_mean']=a@dna[indices,:,j]
        t['low_mean']=b@dna[indices,:,j]
        t['contrast']=t.high_mean-t.low_mean
        z.append(t.assign(mark=key,method='mean',label='evoC'))
    return pd.concat(z,ignore_index=True)


def main():
    d,protein,dna=fixed('lineage')
    x=read(TAB/'normal_lineage_scores.tsv.gz')
    assert d.loc[d.d8.ge(.15),'source_index'].tolist()==x.source_index.tolist()
    ids=np.flatnonzero(d.d8.ge(.15))
    uptake=lineage(x)
    prop=properties(x)
    s=pd.concat([prop,np.log2(uptake+1)],axis=1)
    save=pd.concat([x[['chrom','center','source_index']],uptake,prop[['distance','nCG','GC']]],axis=1)
    write(save,TAB/'history_access_controls.tsv.gz',float_format='%.10g')
    key=pd.read_parquet(TAB/'normal_lineage_groups.parquet',use_threads=False)
    effects=[];libraries=[];balance=[];groups=[]
    for target,conditioning in [('Frank','Zhao'),('Zhao','Frank')]:
        sub=key[(key.rule=='given_'+conditioning)&(key.reference==target)].copy()
        assert np.array_equal(sub.source_index,x.source_index)
        select=sub.value.values!=0
        idx=ids[select]
        high=sub.value.values[select]>0
        view=s[select]
        for model,features in options(target).items():
            if not features:
                a=high/high.sum()
                b=(~high)/(~high).sum()
                error=np.nan
            else:a,b,error=overlap(view[features],high)
            meta=dict(target=target,other=conditioning,model=model,n_high=high.sum(),n_low=(~high).sum(),
                      ess_high=1/(a@a),ess_low=1/(b@b),max_smd=error)
            groups.append(x.loc[select,['chrom','center','source_index']].assign(target=target,model=model,w_high=a,w_low=b))
            columns=NAMES+['d4','d8','d14','Frank_P7','Frank_P60','nCG','GC','distance','base4','base14','raw60','raw7']
            for m in columns+list(uptake):
                v=(uptake if m in uptake else prop).loc[select,m].to_numpy()
                ratio=(np.log2((a@v)/(b@v)) if (v>=0).all() and min(a@v,b@v)>0 else np.nan)
                balance.append(dict(**meta,mark=m,average_high=a@v,average_low=b@v,
                                    difference=(a-b)@v,log_ratio=ratio,standardized=((a-b)@v/v.std()) if v.std()>0 else np.nan))
            observed=measure_weighted(a,b,protein,dna,idx)
            libraries.append(observed.assign(**meta))
            for r in test_scores(observed):effects.append(dict(**meta,**r))
    e=pd.DataFrame(effects)
    ref=read(TAB/'normal_effects.tsv.gz')
    for target,other in [('Frank','Zhao'),('Zhao','Frank')]:
        left=e.query("target==@target and model=='raw'")
        right=ref[(ref.panel=='lineage')&(ref.reference==target)&(ref.rule=='given_'+other)]
        paired=left.merge(right,on=['mark','method','stage'],validate='one_to_one')
        assert len(paired)==len(left)==len(right)
        np.testing.assert_allclose(paired.delta_x,paired.delta_y,atol=2.e-8)
    write(e,TAB/'history_matched.tsv.gz',float_format='%.10g')
    write(pd.concat(libraries,ignore_index=True),TAB/'history_libraries.tsv.gz',float_format='%.10g')
    write(pd.DataFrame(balance),TAB/'history_balances.tsv.gz',float_format='%.10g')
    pd.concat(groups,ignore_index=True).to_parquet(TAB/'history_weights.parquet',index=False,compression='zstd')
    print(e.query("method!='average_log' and stage in ['P12','adult'] and mark in ['ac','atac','core_sum','focal_hmc']").
          pivot(index=['target','model','ess_high','ess_low'],columns=['mark','stage'],values='delta').round(3).to_string())
    print(pd.DataFrame(balance).query("model in ['raw','sequence','third_chromatin','all_measured'] and mark in ['P07_prog','P07_diff','P07_mature','P14_diff','P14_mature','P63_mature','P07_other','P14_other','P63_other']").
          pivot(index=['target','model'],columns='mark',values='log_ratio').round(3).to_string())


if __name__=='__main__':
    main()
