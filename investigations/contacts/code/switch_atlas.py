# investigations/contacts/code/switch_atlas.py
"""Trace individual RNA observations and 3D evidence at the marked switch genes."""
from common import *
from age_rna import RDIR
from multi25 import metadata,CORE
from trans_contacts import OUTPUT
from switch_genes import groups
from scipy.stats import spearmanr
import pyarrow as pa

pa.set_cpu_count(1);pa.set_io_thread_count(1)
FILES={'early':'p12_tads_inferred_integer_counts','adult':'adult_inferred_integer_counts',
       'size':'p12_tads_recovered_joint_library_factors','age':'p12_tads_recovered_joint_ctrl_adult_vs_early',
       'adj':'p12_tads_sex_adjusted_released_subset_genes','te':'adult_te_age_sex_adjusted_genes',
       'joint_mut':'p12_tads_recovered_joint_adult_mut_vs_ctrl'}

def add_rna(g):
    f={k:pd.read_csv(RDIR/(s+'.tsv'),sep='\t') for k,s in FILES.items()}
    # Shared release normalization. Missing early workbook observations stay missing.
    c=f['adult'].set_index('gene_symbol').add_prefix('adult_')
    counts=f['early'].set_index('gene_symbol').join(c,how='inner')
    samples=f['size'].set_index('sample')
    assert counts.columns.to_list()==samples.index.to_list()
    expression=counts.divide(samples.normalized_size_factor,axis=1)
    logs=np.log2(expression+1)
    y=logs.reindex(g.gene)
    tsv(y.reset_index(),'switch_RNA_sample_log2.tsv')
    for stage in ['early','adult']:
        for cond in ['ctrl','mut']:
            use=samples.index[(samples.stage==stage)&(samples.condition==cond)]
            g[f'{stage}_{cond}_log_RNA']=y[use].mean(axis=1).to_numpy()
    g['RNA_mut_vs_early_ctrl']=g.adult_mut_log_RNA-g.early_ctrl_log_RNA
    for suffix in ['age','adj','joint_mut','te']:
        z=f[suffix].set_index('gene_id_unversioned' if suffix=='te' else 'gene_symbol')
        assert z.index.is_unique
        ids=g.ensembl if suffix=='te' else g.gene
        g[suffix+'_lfc']=z.log2FoldChange.reindex(ids).to_numpy()
        g[suffix+'_q']=z.padj.reindex(ids).to_numpy()
    return g

def add_chromatin(g):
    p=pd.read_parquet(CACHE/'multi25.parquet',use_threads=False)
    p=p[p.clean&p.flip&p.both].copy()
    ix=['chrom','tss_bin']
    cols=[f'{age}_{s}' for age in AGES for s in SAMPLES]
    z=p[['chrom','start','P13_me3_bp','adult_me3_bp','me3_shared_bp',*cols]].rename(columns={'start':'tss_bin'})
    g=g.merge(z,on=ix,how='left',validate='many_to_one')
    assert g[cols].notna().all().all()
    g['every_rep_flip']=(g[[f'P13_{s}' for s in CONTROLS]].min(axis=1)>0)&(g[[f'adult_{s}' for s in CONTROLS]].max(axis=1)<0)
    g['every_rep_A']=g[[f'adult_{s}' for s in MUTANTS]].min(axis=1)>0
    g['every_pair_delta']=g[[f'adult_{s}' for s in MUTANTS]].min(axis=1)-g[[f'adult_{s}' for s in CONTROLS]].max(axis=1)
    trans=pd.read_parquet(OUTPUT/'replicates.parquet',use_threads=False)
    t=trans[['chrom','b100']].copy()
    for stage in AGES:
        for tag in ['balanced_AoverB','balanced_activeoverdepleted']:
            x=trans[[stage+'_'+k+'_'+tag for k in SAMPLES]].to_numpy()
            t[stage+'_'+tag]=x[:,3:].mean(axis=1)-x[:,:3].mean(axis=1)
    g['b100']=g.tss//100000
    g=g.merge(t,on=['chrom','b100'],how='left',validate='many_to_one')
    # Retain rank contrasts and DNA on the same TSS-containing bins, allowing missing DNA.
    a=pd.read_parquet(CACHE/'multi25_effects.parquet',use_threads=False)
    fields=[k for k in a if k.endswith(('_baseline','_response'))]
    return g.merge(a[['chrom','start',*fields]].rename(columns={'start':'tss_bin'}),on=ix,how='left',validate='many_to_one')

def summaries(g):
    cases=groups(g)
    select={'all':g.marked_AB,'higher':g.held,'still_A':g.in_A,
              'reversal':cases['reversal'],'A_reversal':g.in_A&cases['reversal'],
              'A_interaction_reversal':g.in_A&cases['reversal_interaction']}
    rows=[]
    for label,ix in select.items():
        q=g[ix]
        trans=q.adult_balanced_AoverB.dropna()
        rows.append([label,len(q),q.every_rep_flip.sum(),q.every_rep_A.sum(),
            (q.every_rep_A&q.every_rep_flip).sum(),q.every_pair_delta.gt(.2).sum(),(q.did>0).sum(),
            len(trans),trans.gt(0).sum(),q.te_lfc.notna().sum(),((q.te_lfc>0)&q.te_q.lt(.05)).sum(),
            q.RNA_mut_vs_early_ctrl.notna().sum(),q.RNA_mut_vs_early_ctrl.gt(0).sum()])
    result=pd.DataFrame(rows,columns=['subset','n','all_ctrl_flip','all_mut_A','all_ctrl_flip_all_mut_A',
           'all_delta_over_0.2','positive_PC1_interaction','n_trans','positive_trans_AoverB','n_TE',
           'significant_up_TE','joint_measurable','adult_mut_higher_than_early_ctrl'])
    print(result.to_string(index=False));tsv(result,'switch_atlas_summary.tsv')
    g['RNA_reversal']=cases['reversal'];g['RNA_reversal_interaction']=cases['reversal_interaction']
    subset=g.loc[g.RNA_reversal]
    fields=['gene','P13_ctrl','P13_change','adult_ctrl','adult_mut','adult_change','did','every_rep_flip','every_rep_A',
            'adult_balanced_AoverB','control_age','adult','interaction','alternate','RNA_mut_vs_early_ctrl',
            'te_lfc','te_q','P12_me3_response','adult_me3_response','adult_total_response','adult_hmc_response']
    print(subset[fields].round(3).to_string(index=False))
    tsv(g,'switch_atlas.tsv')
    tsv(subset[fields],'switch_reversal.tsv')

def main():
    info()
    g=pd.read_csv(OUT/'switch_genes_all.tsv.gz',sep='\t')
    g=g[g.marked_AB].copy()
    g=add_chromatin(add_rna(g))
    summaries(g)
    file_index([RDIR/(k+'.tsv') for k in FILES.values()]+[RDIR.parent/'recovered_interaction.R'],'switch_RNA_files.tsv')
    # Compare coverage in the source control peak sets and rank of individual tracks.
    d=pd.read_parquet(CACHE/'multi25.parquet',use_threads=False).query('clean')
    marks,samples,md=metadata()
    ctrl={};sig={}
    for age in ['P12','adult']:
        r=marks[(marks.stage==age)&(marks.mark=='me3')&(marks.condition=='ctrl')]
        rank=d[r.track].rank(pct=True)*100.
        ctrl[age]=rank.mean(axis=1)
    q=d[d.flip&d.both]
    delta=(ctrl['adult']-ctrl['P12']).loc[q.index]
    ratio=q.adult_me3_bp/q.P13_me3_bp
    stats=pd.DataFrame({'total':[len(q)],'changed_twofold_coverage':[((ratio>=2)|(ratio<=.5)).sum()],
                 'no_overlap':[(q.me3_shared_bp==0).sum()],'median_relative_rank_shift':[delta.median()],
                 'up_10_rank_points':[delta.ge(10).sum()],'down_10_rank_points':[delta.le(-10).sum()],
                 'median_abs_rank_change':[delta.abs().median()]})
    print(stats);tsv(stats,'switch_stability.tsv')

if __name__=='__main__':main()
