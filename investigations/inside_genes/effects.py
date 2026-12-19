# investigations/inside_genes/effects.py
"""Subtract high and low block responses within each gene, then average with frozen assignment weights."""
from blocks import *
from scipy.stats import t as student

MEASURES=['T','M','H','share','untyped']
AGE=['P12','adult','interaction','normal','mut_age','P12_ctrl','adult_ctrl','P12_mut','adult_mut']
CHI=student.ppf(.975,18)


def data():
    meta=read(TAB/'polycomb_reference.tsv')
    for row in meta.itertuples():
        if hash_file(POLY/row.file)!=row.sha256:raise ValueError(('inspect agent updates before reusing weights',row.file))
    p=read(POLY/'me1_blocks_positions.tsv.gz')
    x=pd.read_parquet(TAB/'dna.parquet',use_threads=False)
    assert x.block.equals(p.block)
    for k in ['artifact','cre','gap']:p[k]=x[k]
    f=read(TAB/'coverage_files.tsv')
    d=[]
    for row in f.itertuples():
        file=K/(row.chrom+'.parquet')
        assert hash_file(file)==row.sha256
        d.append(pd.read_parquet(file,use_threads=False))
    t=pd.concat(d,ignore_index=True)
    assert not t.duplicated(['block','mode']).any() and len(t)==len(p)*len(PHENOTYPES)
    out={mode:t[t['mode']==mode].set_index('block').loc[p.block].reset_index() for mode in PHENOTYPES}
    np.testing.assert_allclose(out['all'][LAB_FIELDS],x[LAB_FIELDS],atol=1e-8,equal_nan=True)
    return p,out


def assign(p):
    w=read(POLY/'within_orientation_initial_weights.tsv.gz')
    z=w[(w['mode']=='map30')&(w.area=='internal')]
    results={}
    for (driver,model),v in z.groupby(['driver','match']):
        a=[]
        for name,t in v.groupby('baseline'):
            ix=pd.Index(p.block).get_indexer(t.block)
            assert (ix>=0).all() and p.internal.values[ix].all() and p.expressed.values[ix].all()
            assert np.array_equal(p.id.to_numpy()[ix],t.id.to_numpy())
            assert t.block.is_unique
            u=np.zeros((len(p),2))
            u[ix]=t[['high','low']].to_numpy()
            np.testing.assert_allclose(u.sum(0),1,atol=1e-8)
            a.append(u)
        assert len(a)==(1 if model in ['raw','sequence'] else 2)
        avg=np.mean(a,0)
        results[(driver,model)]=avg
    pairs=read(POLY/'within_orientation_initial_pairs.tsv.gz')
    assert pairs.groupby('split').size().eq(1451).all() and pairs.split.nunique()==36
    assert pairs['mode'].eq('map30').all() and pairs.area.eq('internal').all()
    assert pairs.driver.eq('k36').all() and pairs.match.eq('sequence').all() and pairs.baseline.eq('none').all()
    index=pd.Index(p.block)
    labels=[f'adult_k36me2_{tag}_main_{i}' for tag in ['ctrl','mut'] for i in range(1,7)]
    h=np.log2(p[labels].values+1.)
    gap=h[:,6:]-h[:,:6]
    pair_weights=[];details=[]
    for k,r in pairs.groupby('split',sort=True):
        hl=index.get_indexer(r.high);ll=index.get_indexer(r.low)
        assert (hl>=0).all() and (ll>=0).all()
        assert np.array_equal(r.id,p.id.values[hl]) and np.array_equal(r.id,p.id.values[ll])
        assert r.id.is_unique
        ids=[np.asarray(t.split(','),int)-1 for t in r.iloc[0][['selected','control','checked']]]
        assert sorted(np.ravel(ids))==list(range(6))
        assert (np.array(ids)[:,0]<3).all() and (np.array(ids)[:,1]>=3).all()
        for name,sel in zip(['selected_gap','held_gap'],[ids[0],ids[2]]):
            np.testing.assert_allclose(r[name].values,(gap[hl][:,sel]-gap[ll][:,sel]).mean(1),atol=2.e-7)
        y=np.zeros((len(p),2))
        y[hl,0]=r.weight.values;y[ll,1]=r.weight.values
        np.testing.assert_allclose(y.sum(0),1,atol=1e-8)
        pair_weights.append(y)
        details.append(dict(split=k,selected=r.selected.iloc[0],control=r.control.iloc[0],checked=r.checked.iloc[0],
                            assigned=3 in ids[0],validation=3 in ids[2],control_only=3 in ids[1]))
    np.testing.assert_allclose(results['k36','sequence'],np.mean(pair_weights,0),atol=1.e-12)
    return results,np.stack(pair_weights),pd.DataFrame(details)


def permitted(p,x,w,rule):
    use=np.any(w>0,axis=1)
    ok=x.n.ge(20)
    if rule=='clean':ok&=~(p.cre|p.artifact|p.gap)
    elif rule=='nonempty':ok=x.n.gt(0)
    elif rule=='ample':ok&=x.n.ge(100)&~(p.cre|p.artifact|p.gap)
    elif rule!='covered':raise ValueError(rule)
    # Keep both sides of each gene and every nominated block under every
    # assignment. A selected block being ineligible excludes its entire gene.
    exclude=set(p.id[use&~ok])
    mask=use&~p.id.isin(exclude).values
    assert mask.sum()>0 and x.n.values[mask].min()>0
    return mask


def normalize(w,ok):
    y=w[ok]
    assert np.allclose(y.sum(0)[0],y.sum(0)[1])
    y=y/y.sum(0)[None,:]
    assert np.allclose(y.sum(0),1.)
    return y


def matrix(x):
    labs=x[LAB_FIELDS].to_numpy().reshape(len(x),16,3)
    t,m,h=np.moveaxis(labs,-1,0)
    ratio=np.divide(100*h,m+h,where=m+h>0,out=np.full_like(m,np.nan))
    return np.stack([t,m,h,ratio,t-m-h],axis=-1)


def transformations(mat):
    # The axes are entry, 16 pool offsets and DNA form. Use a direct
    # difference of means, never an indication that two separately tested
    # groups pass different thresholds.
    blocks=mat.reshape(len(mat),4,4,len(MEASURES))
    ec,em,ac,am=np.moveaxis(blocks,1,0)
    delta=np.stack([em-ec,am-ac,am-ac-em+ec,ac-ec,am-em,ec,ac,em,am],axis=1)
    assert np.allclose(delta[:,:,:,:3].sum(3)-2*delta[:,:,:,0],-delta[:,:,:,4],atol=1e-10)
    return delta


def dispersion(measures):
    # Input: four blocked contrasts, or two *independent* sets with unequal
    # variances. A same-index pairing across ages is not assumed in the latter.
    if isinstance(measures,tuple):
        a,b=measures
        va, vb = a.var(axis=0,ddof=1)/4., b.var(axis=0,ddof=1)/4.
        df=(va+vb)**2/(va*va/3+vb*vb/3)
        return student.ppf(.975,df)*np.sqrt(va+vb)
    return student.ppf(.975,3)*measures.std(axis=0,ddof=1)/2


def contrast(p,x,weights,label,genes=False):
    assert x.block.equals(p.block) and np.isfinite(weights).all()
    observed=matrix(x)
    if not np.isfinite(observed).all():
        raise ValueError(('nonidentifiable share',label,np.sum(~np.isfinite(observed))))
    estimates=transformations(observed)
    c=estimates.mean(axis=2)
    piece=weights[:,0]-weights[:,1]
    high,low=np.einsum('nb,njm->bjm',weights,c)
    by_sample=np.einsum('n,njsm->jsm',piece,estimates)
    observed_by_pool=np.einsum('n,nsm->sm',piece,observed)
    np.testing.assert_allclose(by_sample.mean(1),high-low,atol=1e-8)
    aggregate=pd.DataFrame(dict(id=p.id.to_numpy(),high=weights[:,0],low=weights[:,1])).groupby('id').sum()
    np.testing.assert_allclose(aggregate.high,aggregate.low,atol=1e-10)
    codes=pd.Categorical(p.id,categories=aggregate.index).codes
    assert codes.min()>=0
    within=np.zeros((len(aggregate),len(AGE),len(MEASURES)))
    np.add.at(within,codes,c*piece[:,None,None])
    gene_mass=aggregate.high.to_numpy()
    assert gene_mass.min()>0
    within/=gene_mass[:,None,None]
    diff=high-low
    np.testing.assert_allclose(np.einsum('n,nij->ij',gene_mass,within),diff,atol=1e-8)
    # Weights and nominations fixed for omission intervals. Renormalize both
    # sides after each omission.
    ii=pd.Categorical(p.chrom,categories=AUTO).codes
    assert ii.min()>=0
    per=np.zeros((19,len(AGE),len(MEASURES)))
    np.add.at(per,ii,c*piece[:,None,None])
    mass=np.bincount(ii,weights=weights[:,0],minlength=19)
    np.testing.assert_allclose(mass,np.bincount(ii,weights=weights[:,1],minlength=19),atol=1e-9)
    jk=(diff[None,:,:]-per)/(1-mass[:,None,None])
    ci=CHI*np.sqrt(18/19*((jk-jk.mean(0))**2).sum(0))
    bars=[dispersion(by_sample[0]),dispersion(by_sample[1]),dispersion((by_sample[0],by_sample[1])),
          dispersion((by_sample[5],by_sample[6])),dispersion((by_sample[7],by_sample[8]))]
    bars+= [dispersion(by_sample[j]) for j in range(5,9)]
    se=np.stack(bars)
    header=dict(**label,genes=len(gene_mass),blocks=len(x),effective_genes=1./(gene_mass@gene_mass),
                n_dyads=x.n.sum(),retained_mass=label['weight'])
    rows=[];samples=[]
    for j,stage in enumerate(AGE):
        for k,feature in enumerate(MEASURES):
            v=within[:,j,k]
            effect=diff[j,k]
            rows.append(dict(**header,stage=stage,form=feature,high=high[j,k],low=low[j,k],effect=effect,
                  chr_lo=effect-ci[j,k],chr_hi=effect+ci[j,k],pool_lo=effect-se[j,k],pool_hi=effect+se[j,k],
                  gene_mean=v.mean(),gene_median=np.median(v),gene_p10=np.quantile(v,.1),gene_p90=np.quantile(v,.9),
                  negative=(v<0).sum(),positive=(v>0).sum(),more_than_one=(v>1).sum(),less_than_negative_one=(v< -1).sum(),
                  mass_positive=gene_mass@(v>0),mass_negative=gene_mass@(v<0)))
            if stage in ['P12','adult']:
                z=by_sample[j,:,k]
                rows[-1].update(female_1=z[0],female_2=z[1],male_1=z[2],male_2=z[3],first=z[::2].mean(),second=z[1::2].mean())
    if genes:
        meta=p.groupby('id').first().loc[aggregate.index,['name','chrom','strand','gene_bp']]
        vals=within.reshape(len(within),-1)
        table=pd.DataFrame(vals,index=aggregate.index,columns=[f'{k}_{l}' for k in AGE for l in MEASURES])
        write(pd.concat([meta,aggregate,table],axis=1).reset_index(),TAB/'primary_per_gene.tsv.gz',float_format='%.10g')
        for j,row in enumerate(tiles.BIO.itertuples()):
            h=weights.T@observed[:,j]
            for k,f in enumerate(MEASURES):
                samples.append(dict(offset=j,sample_id=row.sample_id,stage=row.stage,sex=row.sex,condition=row.condition,
                              batch=row.batch,feature=f,high=h[0,k],low=h[1,k],difference=observed_by_pool[j,k]))
        write(pd.DataFrame(samples),TAB/'primary_pools.tsv')
    return rows


def individual(p,x,primary,all_splits,meta):
    valid=permitted(p,x,primary,'clean')
    m=transformations(matrix(x.loc[valid])).mean(2)
    rows=[]
    for j,v in enumerate(all_splits):
        coeff=normalize(v,valid)
        d=np.einsum('n,njk->jk',coeff[:,0]-coeff[:,1],m)
        rows.append(dict(split=j,mass=v[valid,0].sum(),**dict(zip([f'{k}_{l}' for k in AGE for l in MEASURES],d.ravel()))))
    df=meta.merge(pd.DataFrame(rows),on='split',validate='1:1')
    write(df,TAB/'all_assignments.tsv')
    diagnostics=[]
    base=all_splits[meta.control_only].mean(axis=0)
    for key,v in [('all',primary),('pair4_has_no_mutant_role',base),('pair4_nomination',all_splits[meta.assigned].mean(axis=0))]:
        coeff=normalize(v,valid)
        d=np.einsum('n,njk->jk',coeff[:,0]-coeff[:,1],m)
        diagnostics.append(dict(panel=key,**dict(zip([f'{k}_{l}' for k in AGE for l in MEASURES],d.ravel()))))
    write(pd.DataFrame(diagnostics),TAB/'index_21.tsv')


def main():
    p,x=data()
    w,splits,factors=assign(p)
    main_key=('k36','sequence')
    main=w[main_key]
    rows=[]
    for (driver,model),v in w.items():
        for unit,t in x.items():
            if (driver,model)!=main_key and unit!='all':continue
            for rule in (['clean','covered','nonempty','ample'] if unit=='all' and (driver,model)==main_key else ['clean']):
                ok=permitted(p,t,v,rule)
                label=dict(driver=driver,model=model,unit=unit,rule=rule,weight=v[ok,0].sum())
                flag=(driver,model)==main_key and unit=='all' and rule=='clean'
                weight=normalize(v,ok)
                rows+=contrast(p[ok].reset_index(drop=True),t[ok].reset_index(drop=True),weight,label,genes=flag)
    out=pd.DataFrame(rows)
    write(out,TAB/'effects.tsv',float_format='%.10g')
    individual(p,x['all'],main,splits,factors)
    view=out.query("driver=='k36' and model=='sequence' and unit=='all' and rule=='clean' and form!='untyped'")
    print(view[['genes','stage','form','high','low','effect','chr_lo','chr_hi','pool_lo','pool_hi','first','second','positive','negative']].round(4).to_string(index=False))


if __name__=='__main__':main()
