# investigations/long_genes/evidence.py
"""One donor-level matrix per assay and one gene-level contrast for the same coordinates."""
from dataclasses import dataclass
from scipy.stats import t as student
from contact_measure import *


def log2(y):
    a=np.asarray(y,float)
    return np.log2(a,where=a>0,out=np.full_like(a,np.nan))


def intervals(b,variance,df):
    se=np.sqrt(variance)
    ci=student.ppf(.975,df)*se
    return dict(estimate=float(b),se=float(se),df=float(df),lo=float(b-ci),hi=float(b+ci))


@dataclass
class Assay:
    name:str
    age:str
    stage:str
    units:str
    labels:list
    genotype:np.ndarray
    nuisance:np.ndarray
    matrix:np.ndarray

    def __post_init__(self):
        self.genotype=np.asarray(self.genotype,dtype=int)
        self.nuisance=np.asarray(self.nuisance,dtype=float)
        self.matrix=np.asarray(self.matrix,dtype=float)
        assert self.genotype.ndim==1 and set(self.genotype)=={0,1}
        assert len(self.labels)==len(self.genotype)==len(set(self.labels))==self.matrix.shape[1]
        assert np.isfinite(self.nuisance).all()
        x=np.column_stack([self.genotype,self.nuisance])
        self.df=len(x)-x.shape[1]
        assert np.linalg.matrix_rank(x)==x.shape[1] and self.df>0
        self.design=x
        self.beta=np.linalg.solve(x.T@x,x.T)
        self.mean=self.matrix.mean(axis=1)
        self.base=self.matrix[:,self.genotype==0].mean(axis=1)
        self.change=self.matrix@self.beta[0]
        self.valid=np.isfinite(self.matrix).all(axis=1)

    def estimate(self,score):
        """Separate group-variance t interval, or residual interval accounting for covariates."""
        y=np.asarray(score)
        assert y.ndim==1 and len(y)==len(self.genotype) and np.isfinite(y).all()
        a=y[self.genotype==0]
        b=y[self.genotype==1]
        co=self.beta@y
        if self.nuisance.shape[1]==1:
            v1=a.var(ddof=1)/len(a)
            v2=b.var(ddof=1)/len(b)
            variance=v1+v2
            df=variance**2/(v1**2/(len(a)-1)+v2**2/(len(b)-1))
            assert np.isclose(co[0],b.mean()-a.mean())
        else:
            variance=np.sum((y-self.design@co)**2)/self.df*np.sum(self.beta[0]**2)
            df=self.df
        assert np.isfinite(variance) and variance>0
        return dict(**intervals(co[0],variance,df),ctrl=a.mean(),mut=b.mean(),n_ctrl=len(a),n_mut=len(b),
                    smallest_pair=b.min()-a.max(),largest_pair=b.max()-a.min())

    def contrast(self,weight):
        i=weight!=0
        assert self.valid[i].all()
        return weight[i]@self.matrix[i]


def categories(z):
    return pd.get_dummies(np.asarray(z),dtype=float).to_numpy()


def interact(young,adult):
    va,vb=young['se']**2,adult['se']**2
    df=(va+vb)**2/(va**2/young['df']+vb**2/adult['df'])
    return intervals(adult['estimate']-young['estimate'],va+vb,df)


def contact_values(c):
    z={}
    for scheme in ['balanced','raw']:
        prefix='' if scheme=='balanced' else 'raw_'
        for name in ['enh','gene']:
            obs,uniform,expected=[log2(c[f'{scheme}_{k}_{name}']) for k in PARTS]
            z[prefix+name]=obs-expected
            z[prefix+name+'_supply']=expected-uniform
            z[prefix+name+'_uniform']=obs-uniform
        z[prefix+'enh_gene']=z[prefix+'enh']-z[prefix+'gene']
        near,mid,far,long=[c[f'{scheme}_cis_{k}'].to_numpy() for k in ['near','mid','far','long']]
        z[prefix+'distant']=log2(long)-log2(mid)
        z[prefix+'trans_cis']=log2(c[scheme+'_observed_all'])-log2(mid+far+long)
    return pd.DataFrame(z)


def contact_matrix(c,gids,part='body'):
    d=c[c.part.eq(part)].reset_index(drop=True)
    assert d['sample'].nunique()==12 and len(d)==12*len(gids)
    assert not d.duplicated(['gid','sample']).any()
    ix=pd.MultiIndex.from_product([gids,LABS],names=['gid','sample'])
    y=d.set_index(['gid','sample']).loc[ix]
    z=contact_values(y)
    frac=y.frac.to_numpy().reshape(-1,12)
    assert np.allclose(frac,frac[:,:1])
    return frac[:,0],{name:z[name].to_numpy().reshape(-1,12) for name in z}


def profiles(t,tag):
    batches=REDUCED.copy()
    lanes=read(HERE.parent/'variant/results/bam_metadata.tsv').set_index('track')
    idx=batches.track.isin(lanes.index)
    batches.loc[idx,'batch']=batches.loc[idx,'track'].map(lanes.flowcell_lane)
    atac=read(HERE.parent/'fragments/results/ATAC_libraries.tsv').set_index('public_name')
    idx=batches.mark.eq('atac')
    batches.loc[idx,'batch']=batches.loc[idx].apply(lambda r:atac.loc['ATAC'+r.condition+str(r.replicate),'collection_date'],axis=1)
    dna=qc_samples()
    b=read(TAB/'intervals.tsv.gz')
    p=read(TAB/'pc1.tsv.gz')
    assert t.gid.equals(b.gid) and t.gid.equals(p.gid)
    t['ncg']=b.ncg
    t['density']=b.nref/b.valid_bp*1000
    t['common_fraction']=b.ncg/b.nref
    t['coverage']=b.frac
    t['pc_fraction']=p[['P13_frac','adult_frac']].min(axis=1)
    h=pd.read_parquet(KEEP/f'{tag}.parquet',use_threads=False)
    t['map_fraction'],contacts=contact_matrix(h,t.gid)
    rna=read(RNA/'public_rnaseq_biology.tsv')
    for stage,age,keys in [('P13','early',slice(0,6)),('adult','adult',slice(6,12))]:
        labels=LABS[keys]
        genotype=[int('mut' in r) for r in labels]
        a=np.ones((6,1))
        yield Assay('PC1',age,stage,'PC1',labels,genotype,a,p[labels].to_numpy())
        for name,v in contacts.items():
            yield Assay(name,age,stage,'log2',labels,genotype,a,v[:,keys])
    for (mark,stage),g in batches.groupby(['mark','stage']):
        z=log2(b[g.track])
        name=mark if mark!='gst' or stage!='P13' else 'gst_P13'
        yield Assay(name,'adult' if stage=='adult' else 'early',stage,'log2',g.track.tolist(),
                    g.condition.eq('mut'),categories(g.batch),z)
    for stage,m in dna.groupby('stage'):
        age='adult' if stage=='adult' else 'early'
        bases=categories(m.sex.astype(str)+'_'+m.batch.astype(str))
        mc,hmc=[100*b[m.sample_id+'_'+v].to_numpy() for v in ['mc','hmc']]
        measurements={'mc':mc,'hmc':hmc,'total':mc+hmc,'share':100*ratio(hmc,mc+hmc)}
        for name,v in measurements.items():
            yield Assay(name,age,stage,'points',m.sample_id.tolist(),m.condition.eq('mutant'),bases,v)
    for stage,m in rna.groupby('stage'):
        age='adult' if stage=='adult' else 'early'
        bases=categories(m.age_days)
        if stage=='p12':bases=np.column_stack([bases,m.sex.eq('male')])
        else:assert m[['age_days','birth_date','collection_date','sex']].drop_duplicates().shape[0]==bases.shape[1]
        counts=read(RNA/f'salmon_{stage}_adjusted_normalized_counts.tsv').set_index('gene_id')
        sig=counts.reindex(t.gene_id)[m.accession].to_numpy()
        yield Assay('exons',age,stage,'log2',m.accession.tolist(),m.condition.eq('mut'),bases,log2(sig+.5))
        if stage=='adult':
            g=read(RNA/'adult_te_genes.tsv').set_index('gene_id')
            sig=g.reindex(t.gene_id)['normalized_'+m.public_name].to_numpy()
            yield Assay('TE',age,stage,'log2',m.public_name.tolist(),m.condition.eq('mut'),bases,log2(sig+.5))


def add_external(t):
    d=pd.read_parquet(KEEP/'public_unmasked.parquet')
    for j,s in enumerate(HEALTHY):
        q=d[d['sample'].eq(s)].set_index('gid').loc[t.gid].reset_index(drop=True)
        pref=contact_values(q)
        lab=['d8','d14'][j]
        t[lab+'_valid']=q.frac
        for k in ['enh','gene','enh_supply','enh_uniform','distant','trans_cis']:
            t[lab+'_'+k]=pref[k]
    x=read(TAB/'external_signal.tsv.gz')
    assert x.gid.equals(t.gid)
    for c in x.columns[1:]:t[c+'_signal']=log2(x[c])
    t['normal_ac']=t.d14_signal-t.d4_signal
    t['normal_hic']=t.d14_enh-t.d8_enh
    t['normal_ex']=np.log2(.5+t.adult_GC_defined_mean_gc_cpm)
    t['P14_ex']=np.log2(.5+t.P14_GC_defined_mean_gc_cpm)
    t['P7_ex']=np.log2(.5+t.P7_GC_defined_mean_gc_cpm)
    t['log_length']=np.log2(t.length)


def assemble(tag):
    t=coords()
    a={}
    v={}
    add_external(t)
    for s in profiles(t,tag):
        k=s.age+'_'+s.name
        assert k not in a,k
        a[k]=s
        v[k+'_base']=s.base
        v[k+'_diff']=s.change
        v[k+'_mean']=s.mean
    t=pd.concat([t,pd.DataFrame(v)],axis=1)
    assert t.columns.is_unique
    # Keep a direct record of the two changed parent genes from the paper's M11 annotation.
    trouble=read(PERT/'published_transcript_discrepancies.tsv')
    trouble=trouble.loc[trouble.panel_type.eq('contact_long_gene')&trouble.changed_parent]
    assert set(trouble.tx)=={'ENSMUST00000193117','ENSMUST00000209346'}
    t['changed_parent']=t.gid.isin(set(trouble.original_gid)|set(trouble.m11_gid))
    t['expressed']=t.adult_mean.ge(10)&t.adult_RNA.notna()
    t['full_support']=(t.biotype.eq('protein_coding')&t.length.ge(100000)&~t.cre&~t.changed_parent&
                       t.ncg.ge(100)&t.coverage.ge(.5)&t.map_fraction.ge(.5)&t.pc_fraction.ge(.5))
    essential=['early_enh','adult_enh','early_PC1','adult_PC1','early_ac','adult_ac','early_ub','adult_ub',
               'early_mc','adult_mc','early_hmc','adult_hmc','adult_atac']
    t['measured']=np.all([a[k].valid for k in essential],axis=0)
    t['main']=t.expressed&t.full_support&t.measured
    return t,a


def run(tag):
    t,a=assemble(tag)
    log=pd.DataFrame([dict(k=k,stage=s.stage,units=s.units,name=s.name,ok_all=s.valid.sum(),
                 ok_main=s.valid[t.main].sum(),n=t.main.sum(),n_control=(s.genotype==0).sum(),n_mutant=(s.genotype==1).sum(),
                 df=s.df, samples=','.join(s.labels)) for k,s in a.items()])
    print('partial support assays',log[log.ok_main.ne(log.n)].iloc[:,:7].to_string(index=False))
    print(t.groupby('panel').agg(total=('gid','size'),coding_support=('full_support','sum'),
           measured=('measured','sum'),expressed=('expressed','sum'),main=('main','sum')).to_string())
    print('uniquely eligible',t.main.sum())
    write(log,TAB/(tag+'_assays.tsv'))
    write(t,TAB/(tag+'_genes.tsv.gz'),float_format='%.10g')
    vals=t.loc[t.main]
    columns=['length','adult_mean','adult_first_baseline','adult_GC_defined_mean_gc_cpm','adult_GC_defined_specificity',
             'adult_enh_base','adult_enh_diff','adult_gene_diff','adult_PC1_diff','adult_distant_diff','adult_RNA',
             'adult_ac_diff','adult_ub_diff','adult_mc_diff','adult_hmc_diff','adult_total_diff','adult_share_diff',
             'early_enh_diff','early_PC1_diff','p12_RNA','early_ac_diff','early_ub_diff','early_mc_diff','early_hmc_diff']
    print(vals.groupby('panel')[columns].mean().T.round(4).to_string())

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('tag',choices=['lab100','lab25'])
    run(p.parse_args().tag)
