# investigations/counts/pools.py
"""Disentangle uncertainty at individual genes from a sharply measured cohort-wide contrast."""
from regional_check import *
from scipy.stats import t as student,false_discovery_control
from itertools import product

AGE=HERE.parent/'progression/results'
MODEL=HERE.parent/'assay_model/results'
MARGINS=[.5,1.,2.]
FIELDS=['mc','hmc','modc','share','unknown']


def lookup():
    q=read(AGE/'switch_genes.tsv.gz')
    original=read(AGE/'switch_quintile_ids.tsv.gz').query("population=='P12_both'")
    source=read(OUTDIR/'adult_genes_records.tsv.gz')
    p=q[['id',*COLUMNS,'name','d14','early_class','secondary_class','early_edgeR_mc','early_edgeR_hmc','early']].merge(
                source[[*COLUMNS,'name','source_idx']],validate='one_to_one')
    assert len(p)==len(q)
    p=p.merge(original[['id','group']],how='left',validate='one_to_one')
    assert p.early_class.sum()==1221 and np.array_equal(p.early_class,p.group.notna())
    calls=read(OUTDIR/'genes_sex_batch_models.tsv.gz').query("method=='edgeR'")
    for k in ['mc','hmc','modc','share']:
        t=calls.loc[calls.mark.eq(k),['source_idx','q','beta']].set_index('source_idx')
        p[k+'_down']=p.source_idx.map((t.q<.05)&(t.beta<0)).eq(True)
        p[k+'_up']=p.source_idx.map((t.q<.05)&(t.beta>0)).eq(True)
    p['early_edge']=p.early.eq('M-H+')&(p.early_edgeR_mc<.05)&(p.early_edgeR_hmc<.05)
    p['reverse']=p.mc_up&p.hmc_down
    p['retain']=p.mc_down&p.hmc_up
    return p,source


def t_intervals(mu,se,df):
    half=student.ppf(.975,df)*se
    return dict(delta=mu,lo=mu-half,hi=mu+half,se=se,df=df)


def estimate(y):
    assert y.shape==(8,) and np.isfinite(y).all()
    z=y[4:]-y[:4]
    r=t_intervals(z.mean(),z.std(ddof=1)/2,3)
    row=dict(control=y[:4].mean(),mutant=y[4:].mean(),**r,min_pair=z.min(),max_pair=z.max(),
             F1=z[0],F2=z[1],M1=z[2],M2=z[3])
    for margin in MARGINS:
        p=max(student.sf((r['delta']+margin)/r['se'],3),student.cdf((r['delta']-margin)/r['se'],3))
        row[f'inside_{margin:g}_p']=p
    return row


def original_tost(y,oh,filt):
    # Standard independent-pool OLS check with sex and batch, no moderation.
    q=np.array([[1,gen,sex,batch] for gen,sex,batch in product([0,1],repeat=3)],float)
    iv=np.linalg.inv(q.T@q)
    coef=y@q@iv
    error=y-coef@q.T
    se=np.sqrt(iv[1,1]*(error*error).sum(axis=1)/4)
    effect=coef[:,1]
    np.testing.assert_allclose(effect,y[:,4:].mean(axis=1)-y[:,:4].mean(axis=1),atol=1.e-9)
    testable=se>1.e-9
    records=[]
    for margin in MARGINS:
        p=np.ones(len(y))
        p[testable]=np.maximum(student.sf((effect[testable]+margin)/se[testable],4),
                                student.cdf((effect[testable]-margin)/se[testable],4))
        passed=false_discovery_control(p)<.05
        for group,idx in [('all',np.ones(len(y),bool)),('opposing_calls',filt)]:
            records.append(dict(unit=oh,group=group,n=idx.sum(),margin=margin,
                        ineligible=(idx&~testable).sum(),near=((np.abs(effect)<margin)&idx).sum(),
                        unadjusted=((p<.05)&idx).sum(),adjusted=(passed&idx).sum()))
    return records


def main():
    p,records=lookup()
    m=read(OUTDIR/'adult_samples.tsv')
    assert m.batch.tolist()==[1,2]*4 and m.condition.tolist()==['control']*4+['mutant']*4
    assert m.sex.tolist()==['female','female','male','male']*2
    tables=[];libraries=[];listings=[]
    for nm,sel in [('historical',p.early_class),('young_transformed',p.secondary_class),('young_edgeR',p.early_edge)]:
        a=p[sel].copy()
        q=pd.qcut(a.d14,5,labels=False)+1
        if nm=='historical':assert np.array_equal(q,a.group)
        a['group']=q
        listings.append(a.assign(panel=nm))
        d=records.set_index('source_idx').loc[a.source_idx]
        rates=[d[m.sample_id+'_'+k].to_numpy(float) for k in ['mc','hmc','modc','total_c']]
        u,v,s,n=rates
        assert (n>0).all()
        for label,y in zip(FIELDS,[u/n,v/n,s/n,np.divide(v,u+v,out=np.full_like(v,np.nan),where=(u+v)>0),(s-u-v)/n]):
            allow=np.ones(len(d),bool) if label!='share' else ((u+v>=10)&((u+v)/n>=.20)).all(axis=1)
            levels={}
            for j in range(1,6):
                keep=q.eq(j).values&allow
                key=dict(panel=nm,mark=label,group=j,n=keep.sum(),reverse=a.reverse.to_numpy()[keep].sum(),
                         retain=a.retain.to_numpy()[keep].sum())
                assert np.isfinite(y[keep]).all()
                level=100*y[keep].mean(axis=0)
                levels[j]=level
                tables.append({**key,**estimate(level)})
                for i,r in enumerate(m.itertuples()):
                    libraries.append(dict(**key,sample_id=r.sample_id,condition=r.condition,sex=r.sex,batch=r.batch,level=level[i]))
            tables.append(dict(panel=nm,mark=label,group='difference',**estimate(levels[5]-levels[1])))
    write(pd.concat(listings),OUTDIR/'early_screen_membership.tsv.gz')
    write(pd.DataFrame(libraries),OUTDIR/'early_screen_pools.tsv',float_format='%.10g')
    w=pd.DataFrame(tables)
    write(w,OUTDIR/'early_screen_effects.tsv',float_format='%.10g')
    print(w[w['group'].isin([1,5,'difference'])&w.mark.isin(['mc','hmc','modc','share'])][
          ['panel','mark','group','n','reverse','retain','delta','lo','hi','inside_1_p']].round(4).to_string(index=False))
    tost=[]
    for unit in ['genes','peaks']:
        r=read(OUTDIR/f'adult_{unit}_records.tsv.gz')
        f=read(OUTDIR/f'{unit}_sex_batch_equivalence.tsv.gz')
        assert np.array_equal(f.source_idx,r.source_idx)
        y=100*r[m.sample_id+'_modc'].to_numpy()/r[m.sample_id+'_total_c'].to_numpy()
        tost.extend(original_tost(y,unit,f.edge_opposed.to_numpy()))
    t=pd.DataFrame(tost)
    write(t,OUTDIR/'unmoderated.tsv')
    print(t.to_string(index=False))


if __name__=='__main__':main()
