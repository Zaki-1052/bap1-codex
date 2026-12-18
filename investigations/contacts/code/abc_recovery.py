# investigations/contacts/code/abc_recovery.py
"""Assess the scope and weighting of the prior ABC comparison."""
from common import *
from scipy.stats import spearmanr
import shutil

KEY=['chr','start','end','TargetGene']
METRICS=['ABC.Score','ABC.Score.Numerator','activity_base','hic_contact_pl_scaled_adj','hic_contact']
SCORES=['dA','dC','dAC','dABC','contact_weighted_dA','activity_weighted_dC','linear_dA','reference_dA']
PRED='EnhancerPredictionsAllPutativeNonExpressedGenes.tsv.gz'
def prediction_file(g):
    return ABC / 'repo/results'/f'{g}_cerebellum'/'Predictions'/PRED

def decompose(d):
    z=d.copy()
    a=z.activity_base_WT; b=z.activity_base_KO
    c=z.hic_contact_pl_scaled_adj_WT; f=z.hic_contact_pl_scaled_adj_KO
    z['dA']=b-a
    z['dC']=f-c
    z['dAC']=z['ABC.Score.Numerator_KO']-z['ABC.Score.Numerator_WT']
    z['dABC']=z['ABC.Score_KO']-z['ABC.Score_WT']
    z['contact_weighted_dA']=(b-a)*(c+f)/2
    z['activity_weighted_dC']=(f-c)*(a+b)/2
    z['linear_dA']=(b-a)*5000/z.distance.clip(lower=5000)
    z['reference_dA']=(b-a)/(z.distance.clip(lower=5000)+1)**.87
    # Roundoff from inputs printed to six decimal places in Step 6.
    err=(z.dAC-z.contact_weighted_dA-z.activity_weighted_dC).abs()
    assert np.all(err<.0001)
    print('max error in product decomposition',err.max())
    return z

def condition_missing(d,g):
    return d[f'hic_contact_pl_scaled_adj_{g}'].eq(0)

def fixed_pairs(d,missing_files):
    z=d.copy()
    changes=[]
    for g in ['WT','KO']:
        missing=condition_missing(d,g)
        missing_genes=d.loc[missing,'TargetGene'].unique()
        print('condition excluded',g,missing.sum(),len(missing_genes))
        assert (missing==(d['quant_'+g.lower()]<.30)).all()
        assert (d.loc[missing,[m+'_'+g for m in METRICS]]==0).all().all()
        usecols=KEY+METRICS+['TargetGeneIsExpressed','distance','isSelfPromoter']
        chunks=[]
        for chunk in pd.read_csv(missing_files[g],sep='\t',usecols=usecols,chunksize=80000):
            m=chunk.TargetGene.isin(missing_genes)
            if m.any(): chunks.append(chunk.loc[m])
        recover=pd.concat(chunks)
        assert not recover.TargetGeneIsExpressed.any()
        original=d.loc[missing,KEY+['distance']].copy()
        original['index_row']=original.index
        data=original.merge(recover,on=KEY+['distance'],how='left',validate='one_to_one')
        assert data[METRICS].notna().all().all() and not data.isSelfPromoter.any()
        assert data['hic_contact_pl_scaled_adj'].gt(0).all()
        z.loc[data.index_row,[m+'_'+g for m in METRICS]]=data[METRICS].to_numpy()
        changes.append(data.assign(reinstated_condition=g))
    return z,pd.concat(changes,ignore_index=True)

def summarize(z,name,registry,genes):
    for label,subset in [('all RNA',z),('RNA padj<0.05',z.loc[z.padj<.05])]:
        a=subset.groupby('TargetGene')[SCORES].sum()
        a['lfc']=subset.groupby('TargetGene').log2FC.first()
        a['pairs']=subset.groupby('TargetGene').size()
        row={'model':name,'subset':label,'n_genes':len(a),'n_pairs':len(subset)}
        for m in SCORES: row[m]=spearmanr(a[m],a.lfc).statistic
        registry.append(row)
        if label=='all RNA': genes[name]=a
    return genes[name]

def main():
    info()
    full=ABC/'results/delta_abc_all_pairs.tsv'
    src=ABC/'results/delta_abc_with_rnaseq.tsv'
    comp=ABC/'results/figures/abc_component_expression/component_correlation_summary.tsv'
    original=MAR/'data/tsvs/figure_4_abc_analysis/4A_delta_abc_with_rnaseq.tsv'
    assert src.read_bytes()==original.read_bytes()
    inputs=[full,src,comp,original]+[ABC/'scripts'/s for s in [
        'step6_delta_abc.py','step7_rnaseq_integration.py','step15_abc_component_vs_expression.R']]
    a=pd.read_csv(full,sep='\t')
    assert not a.duplicated(KEY).any()
    assert ((a['ABC.Score_WT']>=.02)|(a['ABC.Score_KO']>=.02)).all()
    p=pd.read_csv(src,sep='\t')
    q=pd.read_parquet(CACHE/'rna_adult.parquet')
    allz=a.merge(q,left_on='TargetGene',right_on='name',how='inner',validate='many_to_one')
    assert len(allz)==len(p) and not p.duplicated(KEY).any()
    redo=allz.merge(p[KEY+['log2FC']],on=KEY,validate='one_to_one')
    assert len(redo)==len(p) and (redo.log2FC-redo.adult_lfc).abs().max()<5.01e-7
    print('Step 6 pairs',len(a),a.TargetGene.nunique())
    print('Step 7 with RNA',len(p),p.TargetGene.nunique())
    counts=[]
    for nm,x in [('all',a),('RNA',p)]:
        for grp,which in [('all',np.ones(len(x),bool)),('both_positive',x.hic_data_wt&x.hic_data_ko),
                          ('either_positive',x.has_hic_either),('both_zero',~x.has_hic_either),
                          ('inactive_WT',condition_missing(x,'WT')),('inactive_KO',condition_missing(x,'KO')),
                          ('other promoter',x['class'].eq('promoter')),
                          ('nonpromoter',~x['class'].eq('promoter')),
                          ('nonpromoter ≥20 kb', ~x['class'].eq('promoter')&x.distance.ge(20000)),
                          ('all <20 kb',x.distance.lt(20000))]:
            counts.append([nm,grp,int(which.sum()),len(x),x.loc[which,'TargetGene'].nunique(),x.TargetGene.nunique()])
    ct=pd.DataFrame(counts,columns=['cohort','subset','pairs','all_pairs','genes','all_genes'])
    print(ct.to_string(index=False))
    tsv(ct,'abc_denominators.tsv')
    g=pd.read_parquet(CACHE/'genes.parquet')
    d=a.merge(g[['name','quant_wt','quant_ko','chrom','tss','primary','adult_lfc']],
              left_on='TargetGene',right_on='name',how='left',validate='many_to_one')
    assert d.chr.eq(d.chrom).all()
    assert np.allclose(d.distance,np.abs((d.start+d.end)/2-d.tss),atol=.01,rtol=0)
    d=d.merge(p[KEY+['log2FC','padj']],on=KEY,how='left',validate='one_to_one')
    nonexpr={s:prediction_file(s) for s in ['WT','KO']}
    inputs+=list(nonexpr.values())
    fixed,changes=fixed_pairs(d,nonexpr)
    e=pd.read_parquet(CACHE/'elements.parquet')
    coord=['chr','start','end']
    match=fixed.merge(e.rename(columns={'chrom':'chr'})[coord+['act_ko','act_wt','away_tss']],
                      on=coord,how='left',validate='many_to_one')
    assert len(match)==len(fixed)
    for geno in ['WT','KO']:
        np.testing.assert_allclose(match[f'activity_base_{geno}'],match['act_'+geno.lower()],atol=.000001)
    fixed['away_tss']=match.away_tss
    fixed['source_missing']=(condition_missing(d,'WT')|condition_missing(d,'KO'))
    u=decompose(d); v=decompose(fixed)
    np.testing.assert_allclose(u.dAC,d.delta_unnorm,atol=.0000011)
    np.testing.assert_allclose(u.dABC,d.delta_ABC,atol=.0000011)
    changes=changes.merge(u[KEY+['dABC','dAC','log2FC','padj']],on=KEY,validate='one_to_one')
    changes=changes.merge(v[KEY+['dABC','dAC']],on=KEY,validate='one_to_one',suffixes=['_source','_fixed'])
    for m in ['dABC','dAC']:
        changes[m+'_reversed']=changes[m+'_source']*changes[m+'_fixed']<0
    changes['lost_threshold']=changes.dABC_fixed.abs()<=.01
    tab=[]
    for label,df in [('all',changes),('RNA',changes[changes.log2FC.notna()])]:
        for cond,w in [('WT',df[df.reinstated_condition.eq('WT')]),('KO',df[df.reinstated_condition.eq('KO')]),('either',df)]:
            tab.append([label,cond,len(w),w.TargetGene.nunique(),w.dABC_reversed.sum(),w.dAC_reversed.sum(),w.lost_threshold.sum(),
                        (w.dABC_fixed*w.dABC_source<0).where(w.dABC_fixed.abs()>.01,False).sum()])
    summary=pd.DataFrame(tab,columns=['cohort','restored','pairs','genes','reversed_normalized','reversed_product',
                                     'at_or_below_0.01_after_recovery','opposite_and_above_0.01_after_recovery'])
    print(summary.to_string(index=False))
    tsv(summary,'abc_recovery.tsv'); tsv(changes,'abc_restored_pairs.tsv.gz')
    registry=[]; genes={}
    su=u[u.log2FC.notna()]; sv=v[v.log2FC.notna()]
    original_gene=summarize(su,'source',registry,genes)
    prior=pd.read_csv(comp,sep='\t')
    for j in [0,1]:
        for i,key in enumerate(['dAC','dA','dC']):
            np.testing.assert_allclose(registry[j][key],prior.iloc[3*j+i].spearman_rho,atol=.000001,rtol=0)
    fixed_gene=summarize(sv,'restored',registry,genes)
    summarize(sv[~sv.source_missing],'both_eligible',registry,genes)
    summarize(sv[sv['class']=='promoter'],'other_promoters',registry,genes)
    summarize(sv[sv['class']!='promoter'],'nonpromoter',registry,genes)
    summarize(sv[sv.distance<20000],'inside_20kb',registry,genes)
    summarize(sv[sv.distance>=20000],'beyond_20kb',registry,genes)
    distal=sv[sv.distance.ge(20000)&sv['class'].ne('promoter')]
    summarize(distal,'distal_nonpromoter',registry,genes)
    summarize(distal[distal.primary&distal.away_tss],'distal_strict',registry,genes)
    summarize(distal[(distal.hic_contact_WT>0)&(distal.hic_contact_KO>0)],
              'distal_positive_contact_both',registry,genes)
    z=pd.DataFrame(registry)
    print(z.round(4).to_string(index=False))
    tsv(z,'abc_components.tsv')
    compgenes=pd.concat([genes[s].assign(model=s) for s in ['source','restored','distal_nonpromoter']]).reset_index()
    tsv(compgenes,'abc_gene_scores.tsv.gz')
    for m in ['dABC','dAC','dA','dC']:
        print('genes changing summed direction after reinstatement',m,(original_gene[m]*fixed_gene[m]<0).sum())
    file_index(inputs,'abc_files.tsv')
    shutil.copy2(comp,ROOT/'source'/'abc_step15_original.tsv')

if __name__=='__main__': main()
