# investigations/progression/check_switch.py
"""External P21 IP/input, within-age holdouts and individual-pool measurements."""
from data import *
from scipy.stats import t as student,spearmanr

REFS=['P20','P21','P21ratio','P7ratio','P21input','P20inner','P21inner','P20tss','P20around','P21minus7']
MET=['mc','hmc','total','share']


def collection():
    g=read(TAB/'switch_genes.tsv.gz')
    d=read(TAB/'independent_measurements.tsv.gz')
    def values(what):
        return d.loc[d.panel.eq(what)].set_index('id').reindex(g.id).reset_index(drop=True)
    x=values('genes');i=values('inner')
    assert np.array_equal(g.start,x.start) and np.array_equal(g.end+1,x.end)
    assert x.clean.all()
    def mrna(k):return np.log2(k+.01)
    g['P20']=mrna(x.P20_IP)
    np.testing.assert_allclose(g.d14,g.P20,atol=1.e-6)
    g['P21']=mrna(x.P21_IP)
    g['P21ratio']=mrna(x.P21_IP)-mrna(x.P21_input)
    g['P7ratio']=mrna(x.P7_IP)-mrna(x.P7_input)
    g['P21input']=mrna(x.P21_input)
    g['P20inner']=mrna(i.P20_IP)
    g['P21inner']=mrna(i.P21_IP)-mrna(i.P21_input)
    g['P20tss']=mrna(values('tss').P20_IP)
    g['P20around']=mrna((values('left').P20_IP+values('right').P20_IP)/2)
    g['P21minus7']=g.P21ratio-g.P7ratio
    out=read(HERE.parent/'assay_model/results/adult_genes_rounded_models.tsv.gz')
    out=out.loc[out.method=='arcsine']
    src=read(HERE.parent/'spatial/legacy/adult_genes.tsv.gz').reset_index(names='source_idx')
    idx=g[['chrom','start','end','name']].merge(src[['chrom','start','end','name','source_idx']],how='left',validate='one_to_one')
    h=out.pivot(index='source_idx',columns='mark',values='q').loc[idx.source_idx]
    g['adult_pool_both']=h.lt(.05).all(axis=1).values
    t,m=inputs('genes')
    # Preserve interval identity even if the reference sheet changes sort order.
    position=pd.Index(t.id).get_indexer(g.id)
    assert np.all(position>=0) and np.array_equal(t.id.to_numpy()[position],g.id.to_numpy())
    m=m[position]
    assert np.isfinite(m).all()
    s=m.sum(axis=2)
    share=np.divide(100*m[:,:,1],s,where=s>0,out=np.full_like(s,np.nan))
    assert np.isfinite(share[s.min(axis=1)>=20]).all()
    rate=np.stack([m[:,:,0],m[:,:,1],s,share],axis=-1)
    for j,mark in enumerate(MET[:3]):
        for age,off in [('P12',0),('adult',8)]:
            z=rate[:,off+4:off+8,j].mean(axis=1)-rate[:,off:off+4,j].mean(axis=1)
            np.testing.assert_allclose(z,g[age+'_'+mark+'_common'],atol=1.e-6)
    return g,rate


def high_low(x,mask):
    # Same percentile cut points as pandas.qcut when ties are absent.
    u=x[mask&np.isfinite(x)]
    a,b=np.quantile(u,[.2,.8])
    assert a<b
    return np.asarray(mask&(x<=a)),np.asarray(mask&(x>b))


def pool_ci(values,age):
    meta=META.loc[META.stage.eq(age)].copy()
    # P12 analysis includes sex. Adult uses sex and batch, with a sensitivity
    # to the four sex-by-batch paired differences separately.
    x=[np.ones(8),meta.condition.eq('mutant'),meta.sex.eq('male')]
    if age=='adult':x.append(meta.batch.eq(2))
    design=np.column_stack(x)
    df=len(values)-len(x)
    co=np.linalg.lstsq(design,values,rcond=None)[0]
    se=np.sqrt(np.sum((values-design@co)**2)/df*np.linalg.inv(design.T@design)[1,1])
    assert np.isclose(co[1],values[4:].mean()-values[:4].mean())
    hw=student.ppf(.975,df)*se
    return dict(delta=co[1],se=se,lo=co[1]-hw,hi=co[1]+hw,ctrl=values[:4].mean(),mut=values[4:].mean(),
                df=df,paired_min=(values[4:]-values[:4]).min(),paired_max=(values[4:]-values[:4]).max())


def nonoverlapping(g,rate):
    regions={'early_calls':g.early_class,'early_pool':g.secondary_class,
           'early_signs':g.early_raw.eq('M-H+'),'all':np.ones(len(g),bool),
           'other_genes':~g.P12_both,'early_single':g.early_class&~g.overlapping_gene}
    rows=[]
    effect=[]
    samples=[]
    ids=[]
    for pop,mask in regions.items():
        for signal in REFS:
            x=g[signal].to_numpy()
            low,high=high_low(x,mask)
            fields=dict(population=pop,reference=signal)
            for label,sel in [('high',high),('low',low)]:
                q=g.loc[sel]
                ids.append(q[['id']].assign(**fields,group=label))
                rows.append(dict(**fields,group=label,n=len(q),released_high_M=q.adult_switch.sum(),
                     released_high_H=q.adult_persist.sum(),
                     pool_high_M=(q.adult_pool_both&q.late.eq('M+H-')).sum(),
                     pool_high_H=(q.adult_pool_both&q.late.eq('M-H+')).sum(),
                     common_high_M=q.late_raw.eq('M+H-').sum(),common_high_H=q.late_raw.eq('M-H+').sum(),
                     three_marks=(q.late_raw.eq('M+H-')&q.adult_RNA.lt(0)).sum(),
                     known_rna=q.adult_RNA.notna().sum(),
                     score_low=q[signal].min(),score_high=q[signal].max(),
                     ctrl_M=q.adult_mc_base.mean(),ctrl_H=q.adult_hmc_base.mean()))
            for j,metric in enumerate(MET):
                ok=np.ones(len(g),bool) if metric!='share' else rate[:,:,2].min(axis=1)>=20
                v=rate[low&ok,:,j].mean(axis=0)
                w=rate[high&ok,:,j].mean(axis=0)
                h=dict(**fields,metric=metric,high_n=int((high&ok).sum()),low_n=int((low&ok).sum()))
                if signal in ['P20','P21ratio','P7ratio'] and pop in ['early_calls','early_pool','all']:
                    samples.append(META[['sample_id','stage','condition','sex','batch']].assign(**h,high=w,low=v,difference=w-v))
                for k,label in enumerate(AGE):
                    sl=slice(k*8,k*8+8)
                    for side,measured in [('low',v[sl]),('high',w[sl]),('difference',(w-v)[sl])]:
                        effect.append(dict(**h,age=label,side=side,**pool_ci(measured,label)))
    d=pd.DataFrame(rows)
    z=pd.DataFrame(effect)
    print(d.query("population=='early_calls'")[['reference','group','n','released_high_M','released_high_H','pool_high_M','pool_high_H','common_high_M','common_high_H']].to_string(index=False))
    print(z.query("population=='early_calls' and reference in ['P20','P21ratio'] and side=='difference'")[
          ['reference','metric','age','low_n','high_n','delta','lo','hi','paired_min','paired_max']].round(3).to_string(index=False))
    write(d,TAB/'second_study_counts.tsv')
    write(z,TAB/'second_study_effects.tsv',float_format='%.9g')
    write(pd.concat(samples),TAB/'second_study_libraries.tsv.gz',float_format='%.9g')
    write(pd.concat(ids),TAB/'second_study_members.tsv.gz')


def halves(g,r):
    rows=[]
    for k,t in enumerate(product([0,1],repeat=4)):
        j=np.array(t)+np.arange(0,8,2)
        ix=np.setdiff1d(np.arange(8),j)
        discovery=r[:,j[2:]].mean(axis=1)-r[:,j[:2]].mean(axis=1)
        replication=r[:,ix[2:]].mean(axis=1)-r[:,ix[:2]].mean(axis=1)
        adults=r[:,12:].mean(axis=1)-r[:,8:12].mean(axis=1)
        for boundary in [0,.5,1]:
            selected=(discovery[:,0]<-boundary)&(discovery[:,1]>boundary)
            for name in ['P20','P21ratio','P7ratio','P21input']:
                lo,hi=high_low(g[name].values,selected)
                for group,ids in [('high',hi),('low',lo)]:
                    a=adults[ids]
                    b=replication[ids]
                    record=dict(split=k,early_indices=','.join(map(str,j)),cut=boundary,reference=name,group=group,
                            n=int(ids.sum()),replicated_early=((b[:,0]<0)&(b[:,1]>0)).sum(),
                            adult_M=((a[:,0]>0)&(a[:,1]<0)).sum(),adult_H=((a[:,0]<0)&(a[:,1]>0)).sum())
                    for j0,mark in enumerate(MET[:3]):
                        record.update({f'screen_{mark}':discovery[ids,j0].mean(),f'early_{mark}':b[:,j0].mean(),
                                       f'adult_{mark}':a[:,j0].mean()})
                    rows.append(record)
    x=pd.DataFrame(rows)
    write(x,TAB/'early_partitions.tsv',float_format='%.9g')
    print(x.query('cut==.5').groupby(['reference','group'])[['n','replicated_early','early_mc','early_hmc','adult_mc','adult_hmc']].mean().round(3).to_string())
    u=x.set_index(['split','cut','reference','group'])
    f=['early_mc','early_hmc','adult_mc','adult_hmc']
    z=u.xs('high',level='group')[f]-u.xs('low',level='group')[f]
    write(z.reset_index(),TAB/'early_partition_contrasts.tsv',float_format='%.10g')

if __name__=='__main__':
    g,r=collection()
    write(g[['id',*REFS,'early_class','secondary_class','adult_pool_both']],TAB/'signal_validation.tsv.gz')
    nonoverlapping(g,r)
    halves(g,r)
