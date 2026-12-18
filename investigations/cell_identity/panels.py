# investigations/cell_identity/panels.py
"""Test atlas-derived panels in bulk nuclear RNA, keeping the animal as sampling unit."""
from reference import *
from scipy.stats import t
from scipy.stats import false_discovery_control as bh

RNA=HERE.parent/'rna/tables'
STAGES=['p12','adult']
def bulk():
    tables=[]
    logs={}
    for age in STAGES:
        a=pd.read_table(RNA/f'salmon_{age}_adjusted_genes.tsv')
        a=a.loc[~a.gene_symbol.duplicated(keep=False)&a.gene_symbol.notna()].set_index('gene_symbol')
        b=pd.read_table(RNA/f'salmon_{age}_adjusted_normalized_counts.tsv',index_col='gene_id')
        assert b.index.is_unique and a.gene_id.is_unique
        b=b.reindex(a.gene_id)
        b.index=a.index
        ok=a.baseMean>=10
        assert (b.loc[ok].notna().all().all() and np.allclose(a.baseMean[ok],b.loc[ok].mean(axis=1)))
        logs[age]=np.log2(1+b)
        keys=['gene_id','gene_id_unversioned','chrom','start','end','strand','biotype']
        if not tables:base=a[keys]
        else:pd.testing.assert_frame_equal(base,a[keys])
        tables.append(a[['baseMean','log2FoldChange','lfcSE','padj']].add_prefix(age+'_'))
    info=base.join(tables)
    keep=info.chrom.isin([f'chr{i}' for i in range(1,20)])&info.biotype.eq('protein_coding')
    bed=Path(os.environ['REPOS'])/'mariner_hi-c/tads/cre_artifact_blacklist.bed'
    for chrom,start,end,_ in pd.read_table(bed,header=None).values:
        keep&=~(info.chrom.eq(chrom)&info.start.lt(end)&info.end.gt(start))
    info['eligible']=keep&info.p12_baseMean.ge(10)&info.adult_baseMean.ge(10)
    return info,logs

def score_model(y,meta,adjust):
    params=[np.ones(len(meta))]
    if adjust:
        keys=['sex','age_days'] if meta.stage.iloc[0]=='p12' else ['stratum']
        for key in keys:
            params.extend(pd.get_dummies(meta[key],drop_first=True,dtype=float).to_numpy().T)
    params.append(meta.condition.eq('mut').to_numpy(float))
    x=np.column_stack(params)
    assert np.isfinite(y).all() and np.linalg.matrix_rank(x)==x.shape[1]
    def estimate(x,y):
        d=len(y)-x.shape[1]
        inv=np.linalg.inv(x.T@x)
        beta=inv@x.T@y
        se=np.sqrt(np.sum((y-x@beta)**2)/d*inv[-1,-1])
        return beta[-1],se,d
    est,se,d=estimate(x,y)
    h=t.ppf(.975,d)*se
    drop=[]
    for j in range(len(y)):
        k=np.arange(len(y))!=j
        drop.append(estimate(x[k],y[k])[0])
    return dict(delta=est,se=se,df=d,lo=est-h,hi=est+h,p=2*t.sf(abs(est/se),d),
                min_omit=min(drop),max_omit=max(drop))

def make_panels(info):
    z=pd.read_table(OUT/'cluster_umi.tsv.gz',index_col='gene')
    d=pd.read_table(OUT/'cluster_det.tsv.gz',index_col='gene')
    share=z.div(z.sum(axis=1),axis=0)
    panel={}
    meta=pd.read_table(OUT/'kozareva_groups.tsv')
    for cl in share:
        ok=info.eligible.reindex(z.index,fill_value=False)&d[cl].ge(20)&(z.index!='Eomes')
        top=share.loc[ok,cl].sort_values(ascending=False,kind='stable')
        for n in [10,20,50,100]:
            if len(top)>=n:
                panel[f'{cl}_{n}']=top.head(n)
    # High fractions and pairwise posterior markers provide separate tests
    # of rare-cell representation and preferential posterior dissection.
    for f in [.5,.25,.1,.05,.025,.01]:
        ok=(info.eligible.reindex(z.index,fill_value=False)&d.UBC.ge(20)
            &(z.index!='Eomes')&share.UBC.ge(f))
        if ok.any():panel[f'fraction_{f}']=share.loc[ok,'UBC']
    a,b,c=load()
    for grp in ['Granule','Purkinje','MLI1','Bergmann']:
        incl=a.cluster.eq(grp)
        pos=a.region.isin(['IX','X'])
        for side,k in [('IX_X',pos),('other',~pos)]:
            posz=b.loc[incl&k].sum()
            posd=c.loc[incl&k].sum()
            s=posz/z.sum(axis=1)
            ok=(info.eligible.reindex(z.index,fill_value=False)&(posd>=20)&(z.index!='Eomes'))
            panel[grp+'_'+side]=s.loc[ok].nlargest(20)
    # Derive subtype signatures at P0–P14. No minimum raw expression on
    # Eomes or Hcrtr2, which are considered separately as markers.
    mat=pd.read_table(OUT/'sepp_umi.tsv.gz',index_col='gid')
    samples=pd.read_table(OUT/'sepp_groups.tsv',keep_default_na=False)
    label=samples.set_index('sample').group
    for tag,stages in [('postnatal',['P0','P4','P7','P14']),('later',['P4','P7','P14'])]:
        m=samples.loc[samples.stage.isin(stages)]
        t=mat[m['sample']].T.groupby(label).sum().T
        t.index=t.index.map(info.reset_index().set_index('gene_id_unversioned').gene_symbol)
        t=t.loc[t.index.notna()]
        for kind in ['UBC_Hcrtr2','UBC_Trpc3','UBC_diff','UBC']:
            x=t[kind] if kind!='UBC' else t.filter(regex='^UBC_').sum(axis=1)
            s=x/t.sum(axis=1)
            ok=(info.eligible.reindex(s.index)&~s.index.isin(['Eomes','Hcrtr2'])&x.ge(4))
            if ok.sum()>=20:panel['Sepp_'+tag+'_'+kind]=s.loc[ok].nlargest(20)
    return panel,share,z,d

def main():
    info,logs=bulk()
    panel,s,z,d=make_panels(info)
    scores=[];fits=[];members=[]
    all_meta=pd.read_table(RNA/'public_rnaseq_biology.tsv').set_index('accession')
    all_meta['stratum']=all_meta[['sex','age_days','birth_date','collection_date']].astype(str).agg('/'.join,axis=1)
    ref=info.join(s.add_prefix('frac_')).join(z[['UBC','Granule']].add_prefix('umi_')).join(d[['UBC','Granule']].add_prefix('det_'))
    ref.index.name='gene'
    save(ref.reset_index(),'gene_context.tsv.gz')
    for name,rank in panel.items():
        rows=ref.loc[rank.index].assign(panel=name,frac=rank,rank=np.arange(1,len(rank)+1))
        members.append(rows.reset_index())
    save(pd.concat(members),'membership.tsv.gz')
    for age,x in logs.items():
        meta=all_meta.loc[x.columns]
        assert meta.stage.eq(age).all()
        values={name:x.loc[v.index].mean().to_numpy() for name,v in panel.items()}
        for gene in ['Eomes','Hcrtr2','Dnmt1']:
            values[gene]=x.loc[gene].to_numpy()
        contrasts={
             'Eomes_vs_UBC':['Eomes','UBC_20'],
             'UBC_vs_GC':['UBC_20','Granule_20'],
             'Eomes_vs_GC':['Eomes','Granule_20'],
             **{k+'_regional':[k+'_IX_X',k+'_other'] for k in ['Granule','Purkinje','MLI1','Bergmann']},
             **{'Sepp_'+tag+'_subtype':['Sepp_'+tag+'_UBC_Hcrtr2','Sepp_'+tag+'_UBC_Trpc3']
                for tag in ['postnatal','later']}}
        for name,(a,b) in contrasts.items():
            if a in values and b in values:values[name]=values[a]-values[b]
        for name,y in values.items():
            scores.append(meta.reset_index().assign(panel=name,score=y))
            for adjust in [True,False]:
                coef=score_model(y,meta,adjust)
                members=panel[name].index if name in panel else [name] if name in info.index else []
                f=info.loc[members,age+'_log2FoldChange']
                q=info.loc[members,age+'_padj']
                fits.append(dict(panel=name,stage=age,adjust=adjust,**coef,n=len(f),
                                 n_down=(f<0).sum(),n_up=(f>0).sum(),n_missing=f.isna().sum(),
                                 n_down05=((f<0)&(q<.05)).sum(),n_up05=((f>0)&(q<.05)).sum(),
                                 med=f.median() if len(f) else np.nan,
                                 frac_min=panel[name].min() if name in panel else np.nan,
                                 frac_max=panel[name].max() if name in panel else np.nan))
    a=pd.DataFrame(fits)
    a['q']=a.groupby(['adjust','stage']).p.transform(bh)
    save(a,'effects.tsv')
    save(pd.concat(scores),'scores.tsv.gz')
    print(ref.loc[ref.index.isin(focus),['frac_UBC','frac_Granule','adult_log2FoldChange','p12_log2FoldChange']].round(4))
    print(ref.loc[panel['UBC_20'].index,['frac_UBC','frac_Granule','adult_log2FoldChange','p12_log2FoldChange']].round(4))
    print(a.loc[a.adjust & a.panel.str.contains('(?:_20$|^UBC|^Eomes|^fraction|regional|Sepp|Hcrtr2)'),
                ['stage','panel','delta','lo','hi','q','n','n_down','n_up','n_down05','n_up05','frac_min','frac_max']].round(4).to_string(index=False))
if __name__=='__main__':main()
