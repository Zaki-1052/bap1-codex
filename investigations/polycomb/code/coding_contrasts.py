# investigations/polycomb/code/coding_contrasts.py
"""Per-library comparisons at fixed long genes and coverage-aware responses in protein-coding spans."""
from coding_counts import TAB,LONG,N_LIBS,METHODS
from side_evidence import *
from gene_sets_masks import LOCI
import argparse

def fixed_data(label):
    counts=read(TAB/f'coding_{label}_counts.tsv.gz')
    s=read(TAB/f'coding_{label}_libraries.tsv')
    assert len(s)==N_LIBS[label] and s.key.is_unique and s.condition.nunique()==2
    if label=='normal':assert s.condition.to_list()==['P12']*2+['P94']*2
    elif label!='k4':
        n=len(s)//2
        assert s.condition.to_list()==['ctrl']*n+['mut']*n
        assert s.rep.to_list()==list(range(1,n+1))*2
    else:assert s.condition.to_list()==['ctrl']*4+['mut']*3
    assert not counts.duplicated(['mode','scope','id']).any()
    return counts,s

def groups(label):
    sources=read(TAB/'coding_long_sources.tsv')
    for f in sources.itertuples(index=False):
        assert hash_file(LONG/Path(f.path).name)==f.hash
    for tag in ['lab100','lab25']:
        t=read(LONG/f'{tag}_weights.tsv.gz')
        assert t.gid.is_unique
        for k in ['primary','external','external_states']:
            z=t[t[k]!=0].copy()
            assert z.loc[z[k]>0,'panel'].eq('Brd').all()
            assert z.loc[z[k]<0,'panel'].eq('Etv').all()
            h=np.maximum(0,z[k].to_numpy());l=-np.minimum(0,z[k].to_numpy())
            yield tag+'_'+k,'long',z.gid,z.chrom,h,l
    # Gene weights average over assignments. Some genes can have positive weight in both groups.
    d=read(TAB/'coding_genes.tsv.gz')
    q=read(TAB/'gene_cross_weights.tsv.gz').query("scheme=='projection'")
    u=q.merge(d.loc[d.in_701,['id','id10','chrom','eligible','in_701','retained_bp']],on='id10',how='left',validate='1:1')
    assert len(u)==701 and u.in_701.eq(True).all()
    for k,v in [('projection',u.eligible),('retained',u.retained_bp.gt(0))]:
        g=u[v].copy()
        print(label,k,len(g),'weight fractions',g.high.sum(),g.low.sum())
        h=g.high.to_numpy();l=g.low.to_numpy()
        yield 'genes_'+k,'coding',g.id,g.chrom,h/h.sum(),l/l.sum()

def sample_design(meta):
    group=meta.condition
    baseline=group.iat[0]
    gt=group.ne(baseline).astype(float).to_numpy()
    strata=pd.get_dummies(meta.collection,dtype=float).to_numpy()
    x=np.column_stack([strata,gt])
    sex=meta.sex.eq('male').astype(int).to_numpy()
    add=np.column_stack([strata,sex,gt])
    if np.linalg.matrix_rank(add)>np.linalg.matrix_rank(x):x=add
    df=len(meta)-x.shape[1]
    assert np.linalg.matrix_rank(x)==x.shape[1] and df>=2
    inv=np.linalg.inv(x.T@x)
    coef=inv@x.T
    def fit(z,b):
        beta=coef@z
        residual=z-x@beta
        effect=beta[-1]
        width=t.ppf(.975,df)*np.sqrt(inv[-1,-1]*(residual@residual)/df)
        if len(group)%2==0:
            c,m=np.split(z,2)
            np.testing.assert_allclose(effect,m.mean()-c.mean(),atol=1e-8)
        welch=welch4([z[gt==0],z[gt==1]],[-1,1])
        rough=z[gt==1].mean()-z[gt==0].mean()
        return dict(estimate=effect,low=effect-width,high=effect+width,df=df,unpaired=rough,
                welch_low=welch[0],welch_high=welch[1],chr_low=np.quantile(b@coef[-1],.025),
                chr_high=np.quantile(b@coef[-1],.975),first=z[gt==0].mean(),second=z[gt==1].mean(),
                cross_min=z[gt==1].min()-z[gt==0].max(),cross_max=z[gt==1].max()-z[gt==0].min())
    print('design',x.tolist(),flush=True)
    return fit

def contrast(label):
    counts,s=fixed_data(label)
    fit=sample_design(s)
    rows=[];records=[]
    for tag,area,ids,chrom,h,l in groups(label):
        np.testing.assert_allclose([h.sum(),l.sum()],[1.,1.])
        fn=chromosome_draws(chrom.to_numpy())
        for mode in METHODS:
            y=counts[counts.scope.eq(area)&counts['mode'].eq(mode)].set_index('id').loc[ids]
            # Count density per 1 kb per million passing autosomal fragments.
            z=y[s.key].to_numpy(dtype=float)/s[mode].to_numpy()[None,:]*1e6*1000/y.bp.to_numpy()[:,None]
            assert np.isfinite(z).all() and z.min()>=0
            key=dict(mark=label,group=tag,mode=mode,n=len(ids),upper_n=(h>0).sum(),lower_n=(l>0).sum(),
                    ess_upper=1/(h@h),ess_lower=1/(l@l))
            for stat in ['ratio','meanlog']:
                value,boot=population_contrast(z,h,l,fn,stat,pseudo=.025)
                assert np.isfinite(boot).all()
                rows.append(dict(**key,summary=stat,**fit(value,boot)))
                rawh=h@z;rawl=l@z
                for j,r in s.iterrows():
                    records.append(dict(**key,summary=stat,sample=r.key,condition=r.condition,age=r.age,rep=r.rep,
                               high=rawh[j],low=rawl[j],contrast=value[j]))
    t1=pd.DataFrame(rows);t2=pd.DataFrame(records)
    write(t1,TAB/f'coding_{label}_groups.tsv')
    write(t2,TAB/f'coding_{label}_samples.tsv.gz')
    print(t1[t1['mode'].eq('map30')&t1.summary.eq('ratio')][['group','n','upper_n','lower_n','estimate','low','high','chr_low','chr_high']].round(3).to_string(index=False))

def gene_effects(label,model='coding_map30_depth_main'):
    group='ref' if model.startswith('ref') else 'coding'
    q=read(TAB/f'coding_{label}_models.tsv.gz')
    selected=q[q.model.eq(model)].copy()
    assert len(selected)>1000 and selected.id.is_unique
    m=read(TAB/f'coding_{label}_overview.tsv').set_index('model').loc[model]
    assert ((selected.logFC.gt(0)&selected.q.lt(.05)).sum()==m.gain and
            (selected.logFC.lt(0)&selected.q.lt(.05)).sum()==m.loss)
    d=read(TAB/('coding_genes.tsv.gz' if group=='coding' else 'coding_references.tsv.gz'))
    use=d.reported if model.startswith(('ref_width','ref_raw')) else d.eligible
    d=d[use].reset_index(drop=True)
    assert len(d)==m.n and selected.id.isin(d.id).all()
    return d.merge(selected,on='id',validate='1:1',how='left')

def populations(d):
    measured=d.expressed
    yes=d.reported.eq(True);no=d.reported.eq(False)
    return {'all':d.eligible,'intact':d.intact,'partial':~d.intact,'no_coding_overlap':~d.overlapping_gene,
            'matched_ref_reported':yes,'matched_ref_missing':no,'in701':d.in_701,
            'paired_rna':d.paired_rna,'expressed':measured,'expressed_intact':measured&d.intact,
            'long':d.gene_bp.ge(100000),'long_expressed':d.gene_bp.ge(100000)&measured,
            'long_expressed_absent':d.gene_bp.ge(100000)&measured&no,
            'long_expressed_present':d.gene_bp.ge(100000)&measured&yes,
            'long_expressed_effect_down':d.gene_bp.ge(100000)&measured&d.adult_lfc.lt(-.5),
            'long_expressed_effect_up':d.gene_bp.ge(100000)&measured&d.adult_lfc.gt(.5),
            'long_expressed_unresolved':d.gene_bp.ge(100000)&measured&d.adult_lfc.between(-.5,.5),
            'short_expressed':d.gene_bp.lt(100000)&measured}

def overview(label):
    d=gene_effects(label)
    records=[]
    for key,use in populations(d).items():
        x=d[use]
        a=x[x.logFC.notna()]
        assert len(a)>0
        u=a[a.expressed]
        def rho(w):
            if len(u)<10:return np.nan
            return st.spearmanr(u.logFC,u[w]).statistic
        records.append(dict(mark=label,group=key,n=len(x),n_tested=len(a),median_gene_bp=x.gene_bp.median(),
                 median=a.logFC.median(),mean=a.logFC.mean(),q10=a.logFC.quantile(.1),q90=a.logFC.quantile(.9),
                 neg=a.logFC.lt(0).sum(),pos=a.logFC.gt(0).sum(),up=((a.logFC>0)&(a.q<.05)).sum(),
                 down=((a.logFC<0)&(a.q<.05)).sum(),above_half=a.logFC.gt(.5).sum(),below_half=a.logFC.lt(-.5).sum(),
                 n_rna=len(u),rho_adult=rho('adult_lfc'),rho_early=rho('early_lfc'),rho_age=rho('interaction_lfc')))
    out=pd.DataFrame(records)
    write(out,TAB/f'coding_{label}_subsets.tsv')
    print(out[['group','n','n_tested','median','up','down','n_rna','rho_adult']].round(3).to_string(index=False))
    b=d[d.name.isin(LOCI)].copy()
    assert len(b)==len(LOCI)
    write(b,TAB/f'coding_{label}_examples.tsv')
    print(b[['name','logFC','q','Fold','FDR','adult_lfc']].round(3).to_string(index=False))

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('label',choices=list(N_LIBS))
    a=p.parse_args().label
    contrast(a)
    if a!='k4':overview(a)
