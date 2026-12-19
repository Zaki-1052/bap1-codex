# investigations/polycomb/code/gene_locations.py
"""Do different age effects at intragenic H2AK119ub sites also appear at the corresponding gene starts?"""
from gene_timing import *
from side_evidence import effect

MARKERS={'adult':['me3','ac','ub','k36me2','k36me3','atac','z','ring'],'P12':['me3','ac','ub']}
def column_keys(age,mark):
    if mark=='me3':return ordered_tracks(age)
    if mark=='k36me2':return [f'adult_k36me2_{gt}_main_{i}' for gt in ('ctrl','mut') for i in range(1,7)]
    return [k for gt in ('ctrl','mut') for k in tracknames(mark,gt,age)]

def prepare():
    x,raw,meta=assign_genes()
    use=x.baseMean.ge(100).to_numpy()
    d=x[use].reset_index(drop=True)
    assert len(d)==760 and d.ensembl.is_unique
    raw=raw[use]
    cols=[k for stage,marks in MARKERS.items() for mark in marks for k in column_keys(stage,mark)]
    q=fetch('genes','tss').set_index('ensembl',verify_integrity=True).loc[d.ensembl].reset_index()
    assert d.chrom.equals(q.chrom) and (q.end-q.start).eq(2000).all() and d.id25.equals(q.gene_id)
    loc=fetch('ub','local',columns=['row','chrom','start','end',*cols]).set_index('row').loc[d.row].reset_index()
    assert d.chrom.equals(loc.chrom) and (loc.start==d.center-2000).all()
    # Require that normalized promoter signal and local interval use distinct sequence.
    use0=(q.start>=loc.end)|(q.end<=loc.start)
    use0 &= clean(q).clean&~overlap_mask(q,bed(GAPS))
    whole=fetch('genes','body').set_index('ensembl',verify_integrity=True).loc[d.ensembl].reset_index()
    assert d.chrom.equals(whole.chrom)
    strict=whole.clean & ~overlap_mask(whole,bed(GAPS))
    interior=pd.read_parquet(RET/'interior.parquet',use_threads=False)
    interior=interior[interior.definition.eq('disjoint')].set_index('ensembl',verify_integrity=True).reindex(d.ensembl).reset_index()
    extended=read(TAB/'gene_interiors_k36.tsv.gz').set_index('ensembl').reindex(d.ensembl)
    np.testing.assert_allclose(interior.tiles,extended.tiles,equal_nan=True)
    for gt in ('ctrl','mut'):
        k=f'adult_k36me2_{gt}_main_4'
        assert k not in interior
        interior[k]=extended[k].to_numpy()
    usable=interior.tiles.ge(5)
    all3=use0&usable
    print('n',len(d),'disjoint promoter',use0.sum(),'full body',strict.sum(),'disjoint body >=5 kb',usable.sum(),'intersection',all3.sum())
    profiles={'local':loc[cols],'tss':q[cols],'interior':interior[cols],'whole':whole[cols]}
    masks={'local':np.ones(len(d),bool),'tss':use0.to_numpy(),'interior':usable.to_numpy(),'whole':strict.to_numpy()}
    d['promoter_ok']=use0;d['interior_ok']=usable;d['tss25']=q.tss;d['body_ok']=strict
    d['interior_tiles']=interior.tiles
    d['early_start']=np.log2(1+raw[:,(meta.stage=='p12')&(meta.condition=='ctrl')]).mean(axis=1)
    for area in ['local','tss','interior']:
        for stage,marks in MARKERS.items():
            for mark in marks:
                if stage=='P12' or mark not in ['me3','ac','ub','atac','z','k36me2']:continue
                m=profiles[area][column_keys(stage,mark)].to_numpy(float)
                a,b=np.split(np.log2(1+m),2,axis=1)
                d[f'{area}_{mark}_start']=a.mean(axis=1)
                d[f'{area}_{mark}_change']=(b-a).mean(axis=1)
    return d,raw,meta,profiles,masks

def project(d,profiles,masks,weights,name):
    estimates=[];raw=[];shared=[]
    fixed={};all3=masks['tss']&masks['interior']
    labels=[('local',masks['local']),('tss',masks['tss']),('interior',masks['interior']),('whole',masks['whole'])]
    labels+=[(f'{a}_common',all3) for a in ('local','tss','interior')]
    for area,use in labels:
        g=profiles[area.removesuffix('_common')]
        h,l=weights[use].T
        mass0=(h.sum(),l.sum())
        h/=h.sum();l/=l.sum()
        context=dict(contrast=name,area=area,n=use.sum(),upper_mass=mass0[0],lower_mass=mass0[1],effective_upper=1/(h@h),effective_lower=1/(l@l))
        fname=chromosome_draws(d.chrom.to_numpy()[use])
        by_age={}
        for stage,marks in MARKERS.items():
            for mark in marks:
                k=column_keys(stage,mark)
                v=g.loc[use,k].to_numpy(dtype='f8')
                assert np.isfinite(v).all() and v.min()>=0 and len(k)%2==0
                for op in ['ratio','meanlog']:
                    u=v if op=='ratio' else np.log2(1+v)
                    hi=h@u;lo=l@u
                    assert np.all(hi>0) and np.all(lo>0)
                    if op=='ratio':scores=np.log2(hi/lo)
                    else:scores=hi-lo
                    HH=fname(h[:,None]*u)/fname(h[:,None])
                    LL=fname(l[:,None]*u)/fname(l[:,None])
                    diff=np.log2(HH/LL) if op=='ratio' else HH-LL
                    out=effect(scores,diff)
                    feature=dict(**context,stage=stage,mark=mark,measure=op)
                    a,b=np.split(hi,2);c,e=np.split(lo,2)
                    z=np.log2 if op=='ratio' else np.asarray
                    U=(z(b)-z(a)).mean();L0=(z(e)-z(c)).mean()
                    np.testing.assert_allclose(U-L0,out['estimate'],atol=1.e-6)
                    estimates.append({**feature,**out,'upper_effect':U,'lower_effect':L0})
                    if mark in ['me3','ac']:
                        raw.extend([{**feature,'track':s,'upper':p,'lower':q,'comparison':r} for s,p,q,r in zip(k,hi,lo,scores,strict=True)])
                    if mark=='me3':
                        by_age[stage,op]=scores
                        if area.endswith('_common'):fixed[area,stage,op]=scores
        for op in ['ratio','meanlog']:
            v=[by_age[stage,op] for stage in ['P12','adult']]
            shared.append(dict(**context,measure=op,**age_estimate(v)))
    for area in ['tss_common','interior_common']:
        for op in ['ratio','meanlog']:
            v=[fixed['local_common',stage,op]-fixed[area,stage,op] for stage in ['P12','adult']]
            shared.append(dict(contrast=name,area='local_minus_'+area,n=all3.sum(),measure=op,**age_estimate(v)))
    return estimates,raw,shared

def summarize(name,x,w,raw,meta):
    # Reuse the same adjusted gene-level effects and compute a library-level interval separately.
    rows=[]
    high,low=w.T
    fn=chromosome_draws(x.chrom.to_numpy())
    h=fn(high[:,None]).ravel();l=fn(low[:,None]).ravel()
    for t0 in ['log2_'+v for v in ARN]+['early_start','local_me3_change','local_ac_change','local_ub_change',
              'local_k36me2_change','tss_ac_change','tss_me3_change','tss_ub_change','tss_z_change','tss_atac_change',
              'interior_me3_change','interior_ac_change','interior_ub_change','interior_z_change','interior_atac_change']:
        a=x[t0].to_numpy()
        assert np.isfinite(a).all()
        b=fn((a*high)[:,None]).ravel()/h-fn((a*low)[:,None]).ravel()/l
        c,d=np.quantile(b,[.025,.975])
        rows.append(dict(contrast=name,measure=t0,upper=a@high,lower=a@low,estimate=a@(high-low),chr_low=c,chr_high=d))
    sample=(high-low)@np.log2(1+raw)
    return rows,[dict(contrast=name,**rec) for rec in linear(sample,meta)]
def run():
    d,raw,meta,profiles,masks=prepare()
    original=read(TAB/'timing_gene_weights.tsv.gz').query("contrast=='expressed'").set_index('landmark').loc[d.landmark]
    assert original.id10.to_list()==d.id10.to_list()
    w0=original[['w_high','w_low']].to_numpy()
    estimates,libraries,timing=project(d,profiles,masks,w0,'all_expressed')
    prev=read(TAB/'timing_gene_histone.tsv').query("contrast=='expressed'")
    test=next(v for v in timing if v['measure']=='ratio' and v['area']=='local')
    for k in ('early','adult','interaction'):np.testing.assert_allclose(test[k],prev[k].item(),atol=1e-6)
    use=masks['tss']&masks['interior']
    x=d[use].reset_index(drop=True)
    core=['early_start','log2_early_genotype']
    variants={'same_genes':[],'early_RNA':core,
              'early_RNA_and_local':core+['e_me3_c','e_me3_d','e_ub_c','e_ub_d','e_ac_c','e_ac_d'],
              'promoter_H3K27':core+['tss_me3_start','tss_me3_change'],
              'promoter_ac':core+['tss_ac_start','tss_ac_change'],
              'promoter':core+[f'tss_{m}_{v}' for m in ['ac','ub','me3','atac','z'] for v in ['start','change']],
              'body':core+[f'interior_{m}_{v}' for m in ['ac','ub','me3','atac','z'] for v in ['start','change']]}
    variants['both']=list(dict.fromkeys(variants['promoter']+variants['body']))
    effects=[];sample=[];details=[];assignments=[];failed=[]
    for name,extra in variants.items():
        print('test',name,len(x),flush=True)
        w,info,problems=assign_weights(x,name,extra)
        details.extend(info);failed.extend(problems)
        assignments.append(pd.DataFrame(dict(contrast=name,landmark=x.landmark,id10=x.id10,w_high=w[:,0],w_low=w[:,1])))
        a,b=summarize(name,x,w,raw[use],meta)
        effects.extend(a);sample.extend(b)
    values=pd.DataFrame(estimates)
    t0=values.query("stage=='adult' and measure=='ratio' and area in ['local_common','interior_common','tss_common']")
    print(t0[['area','mark','n','upper_effect','lower_effect','estimate','chr_low','chr_high','unpaired_low','unpaired_high']].round(3).to_string(index=False))
    u=pd.DataFrame(effects)
    show=['log2_early_genotype','log2_adult_genotype','log2_genotype_age_interaction','local_me3_change','tss_me3_change','tss_ac_change','interior_me3_change','interior_ac_change']
    print(u[u.measure.isin(show)].pivot(index='contrast',columns='measure',values='estimate')[show].round(3).to_string())
    write(values,TAB/'gene_locations.tsv.gz')
    write(pd.DataFrame(libraries),TAB/'gene_location_library.tsv.gz')
    write(pd.DataFrame(timing),TAB/'gene_location_timing.tsv')
    write(u,TAB/'gene_rematch.tsv')
    write(pd.DataFrame(sample),TAB/'gene_rematch_rna.tsv')
    write(pd.DataFrame(details),TAB/'gene_rematch_splits.tsv.gz')
    write(pd.concat(assignments),TAB/'gene_rematch_weights.tsv.gz')
    write(pd.DataFrame(failed,columns=['contrast','split','reason']),TAB/'gene_rematch_failures.tsv')
    c=['landmark','chrom','center','id10','id25','name','ensembl','tss25','promoter_ok','interior_ok','body_ok','interior_tiles','early_start']+[k for k in d if k.startswith(('local_','tss_','interior_'))]
    write(d[list(dict.fromkeys(c))],TAB/'gene_location_sites.tsv.gz')
if __name__=='__main__':run()
