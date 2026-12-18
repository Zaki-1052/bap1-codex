# investigations/cell_identity/robustness.py
"""Mixture sensitivity, regional and detection controls for Eomes."""
from panels import *
from chromatin import CG,cgrates,fetch,cg
from external_contrasts import compare,test

def low_markers():
    info=pd.read_table(OUT/'gene_context.tsv.gz',index_col='gene')
    meta=pd.read_table(RNA/'public_rnaseq_biology.tsv').set_index('accession')
    meta['stratum']=meta[['sex','age_days','birth_date','collection_date']].astype(str).agg('/'.join,axis=1)
    # Strongly specific markers were mostly lost under our prespecified bulk filter.
    # Use independent atlas specificity with minimal evidence in the reference.
    ubc=info.loc[info.det_UBC.ge(20)&info.frac_UBC.gt(.50)&info.biotype.eq('protein_coding')]
    six=info.loc[info.det_UBC.ge(350)&info.frac_UBC.ge(.45)]
    assert len(six)==6
    assays=[]; values=[]; rows=[]
    for age,g in meta.groupby('stage'):
        counts=pd.read_table(RNA/f'salmon_{age}_adjusted_normalized_counts.tsv',index_col='gene_id')
        for name,group in [('above_half',ubc),('six',six)]:
            m=group.loc[group.gene_id.isin(counts.index)]
            a=counts.loc[m.gene_id,g.index]
            a.index=m.index
            missing=group.loc[~group.gene_id.isin(counts.index)]
            print('missing in normalized count table',age,name,missing.index.to_list())
            assert not a.isna().any().any()
            values.append(group.reset_index().set_index('gene').join(a).assign(stage=age,group=name).reset_index())
            marker=info.loc['Eomes']
            target=np.log2(counts.loc[marker.gene_id,g.index].to_numpy()+1)
            for method,y in [('sum',np.log2(a.sum(axis=0).to_numpy()+1)),
                             ('mean_log',np.log2(a+1).mean(axis=0).to_numpy())]:
                assays.append(g.reset_index().assign(group=name,method=method,score=y,eomes=target))
                for op,score in [('panel',y),('Eomes_minus_panel',target-y)]:
                    rows.append(dict(stage=age,group=name,n=len(m),n_atlas=len(group),method=method,contrast=op,
                                     mean_aggregate=a.sum(axis=0).mean(),**score_model(score,g,True)))
    save(pd.concat(values),'strong_markers.tsv')
    save(pd.concat(assays),'strong_scores.tsv')
    save(pd.DataFrame(rows),'strong_effects.tsv')
    print(pd.DataFrame(rows).round(3).to_string(index=False))

def spatial():
    m,z,d=load()
    focus=m.assign(umis=z.Eomes,det=d.Eomes,grp=m.cluster.where(m.cluster.isin(['Granule','UBC']),'Other'))
    other=m.cluster.ne('UBC')
    rows=[]
    for col in [['mouse','region'],['region'],['mouse'],['sub']]:
        pieces=[]
        for grp,k in [('g',m.cluster.eq('Granule')),('u',~other),('o',other&m.cluster.ne('Granule'))]:
            a=focus[k].groupby(col)[['umis','det','umi','n_nuclei']].sum()
            pieces.append(a.add_prefix(grp+'_'))
        x=pd.concat(pieces,axis=1).fillna(0)
        x['total']=x.g_umis+x.u_umis+x.o_umis
        x['ubc_share']=x.u_umis/x.total
        x['gc_share']=x.g_umis/x.total
        x['ubc_freq']=x.u_n_nuclei/(x.u_n_nuclei+x.g_n_nuclei+x.o_n_nuclei)
        for grp in 'guo':
            x[grp+'_cpm']=x[grp+'_umis']*1e6/x[grp+'_umi']
        save(x.reset_index(),'by_'+'_'.join(col)+'.tsv')
        if col==['mouse','region']:
            print('no observed UBCs',len(x[x.u_n_nuclei==0]),x[x.u_n_nuclei==0].g_umis.sum())
            print('Eomes by mouse × region',x.g_cpm.min(),x.g_cpm.max())
        if col==['region'] or col==['mouse']:
            print(x[['g_umis','u_umis','o_umis','ubc_share','gc_share','g_cpm','u_cpm','ubc_freq']].round(4))
    # Composition-only counterfactual. Delete all UBC-attributed molecules
    # while keeping all others fixed. Ignore the slight total RNA change.
    s=pd.read_table(OUT/'gene_context.tsv.gz',index_col='gene').loc['Eomes']
    coef=s.adult_log2FoldChange
    pct=s.frac_UBC
    print('UBC deletion limit',np.log2(1-pct),'observed required share',1-2**coef,
          'fold in UBC:non-UBC odds', (2**(-coef)-1)/(pct/(1-pct)))

def temporal():
    rows=[];libs=[];results=[]
    p=fetch('genes','tss').query("name=='Eomes'")
    b=fetch('genes','body').query("name=='Eomes'")
    assert len(p)==len(b)==1
    for label,item in [('promoter',p),('body',b)]:
        cg(rows,libs,dict(region=label,ncg=int(item.ncg.iloc[0])),100*cgrates(item)[0])
    # Explicit test of difference in the two reciprocal estimates.
    d=pd.concat(libs)
    for key,g in d.groupby(['region','mark']):
        r=g.pivot(index='sample_id',columns='stage',values='value')
        items={}
        for age,h in CG.groupby('stage'):
            vals=r.loc[h.sample_id,age].to_numpy()
            items[age]=test(vals,h.condition.eq('mutant'),h.sex+'_'+h.batch.astype(str))
        results.append(dict(region=key[0],mark=key[1],**compare(items,'P12','adult')))
    print('Adult minus P12',pd.DataFrame(results).round(3))
    save(pd.DataFrame(results),'dna_interactions.tsv')

def context():
    x=pd.read_table(OUT/'promoter_context.tsv.gz')
    print('records and nonmissing',len(x),x.worst_rank.notna().sum())
    cols=['P12_RNA','adult_RNA','P12_ac','adult_ac','adult_atac']
    for v in [cols,cols+['P12_me3','adult_me3'],cols+['P12_me3','adult_me3','P12_ub','adult_ub']]:
        u=x[[c+'_rank' for c in v]]
        assert u.notna().all().all()
        worst=u.max(axis=1)
        print(v, 'Eomes worst, rank and top 5',worst[x.name.eq('Eomes')].item(),
              worst.rank()[x.name.eq('Eomes')].item(),x.name[worst.nsmallest(5).index].tolist())
    for col in x.filter(regex='_absolute$'):
        rank=x[col].rank(ascending=('ac_' in col)).loc[x.name.eq('Eomes')].item()
        print('absolute',col,rank)

if __name__=='__main__':
    low_markers()
    spatial()
    temporal()
    context()
