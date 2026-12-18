# investigations/contacts/code/age_rna.py
"""Was normal developmental silencing actually measured in the linked genes?"""
from common import *
from scipy.stats import spearmanr
from itertools import combinations

RDIR=ROOT.parent/'rna/tables'
FILES={'adult':'adult_genes','young':'p12_tads_genes','control_age':'young_vs_adult_ctrl_genes',
       'interaction':'p12_tads_recovered_joint_genotype_age_interaction',
       'alternate':'p12_early_modality_recovered_joint_genotype_age_interaction'}

def inputs():
    q={}
    for name,stem in FILES.items():
        fn=RDIR/(stem+'.tsv')
        z=pd.read_csv(fn,sep='\t')
        assert z.gene_symbol.is_unique
        q[name]=z.set_index('gene_symbol')
    d=pd.DataFrame(index=q['adult'].index)
    for label,tab in q.items():
        sign=-1 if label=='control_age' else 1
        d[label]=sign*tab.log2FoldChange
        d[label+'_padj']=tab.padj
        d[label+'_mean']=tab.baseMean
    a=q['control_age']
    ctrl=[c for c in a if c.startswith('ctrl_adult')]
    young=[c for c in a if c.startswith('ctrl_young')]
    assert len(ctrl)==7 and len(young)==5
    verify=np.log2((a[young].mean(axis=1)+1)/(a[ctrl].mean(axis=1)+1))
    print('RNA age logFC vs young/adult normalized means',verify.corr(a.log2FoldChange))
    assert verify.corr(a.log2FoldChange)>.95
    return d,q

def gene_table(d):
    src=pd.read_csv(OUT/'original_loci_check.tsv.gz',sep='\t').dropna(subset=['gene'])
    verify=src.merge(d[['adult']],left_on='gene',right_index=True,how='inner',validate='many_to_one')
    ok=verify.log2FoldChange.notna()
    print('agreement with source adult estimates',len(verify),ok.sum(),(verify.adult-verify.log2FoldChange).abs().max())
    assert ok.sum()==src.log2FoldChange.notna().sum()
    np.testing.assert_allclose(verify.loc[ok,'adult'],verify.loc[ok,'log2FoldChange'],atol=1.e-6)
    g=src.groupby('gene').agg(n=('dpc','size'),chrom=('chrom','first'),early_pc=('early','mean'),
        adult_pc=('dpc','mean'),adult_mut=('adult_mut','mean'),adult_ctrl=('adult_ctrl','mean'),
        trans=('dTransA_KO','mean'),any_held=('grp',lambda x:'held' in x.values),
        all_held=('grp',lambda x:all(x.eq('held'))),any_lower=('grp',lambda x:'flips' in x.values))
    g['pc_interaction']=g.adult_pc-g.early_pc
    g['class']=np.select([g.adult_pc.gt(.2),g.adult_pc.lt(0.)],['higher','lower'],default='middle')
    return g.join(d,how='left')

def contrast_table(g,d):
    rows=[]
    cohorts={'all adult RNA':d,'original gene labels':g,'higher':g[g['class']=='higher'],
           'middle':g[g['class']=='middle'],'lower':g[g['class']=='lower'],'any_held':g[g.any_held],
           'all_held':g[g.all_held],'in_A':g[g.adult_mut>0],'genotype_up':g[(g.adult>0)&(g.adult_padj<.05)]}
    for name,grp in cohorts.items():
        for label in FILES:
            s=grp.dropna(subset=[label])
            v=s[label]; sig=s[label+'_padj']<.05; strong=s[label+'_padj']<.005
            rows.append([name,label,len(grp),len(s),v.mean(),v.median(),(v<0).sum(),(v>0).sum(),
                ((v<0)&sig).sum(),((v>0)&sig).sum(),((v<0)&strong).sum(),((v>0)&strong).sum(),
                ((v<-.5)&sig).sum(),((v>.5)&sig).sum()])
    stats=pd.DataFrame(rows,columns=['cohort','rna','gene_labels','n','mean','median','negative','positive',
           'negative_q05','positive_q05','negative_q005','positive_q005','negative_q05_half','positive_q05_half'])
    print(stats[stats.rna.isin(['adult','control_age','interaction'])].round(4).to_string(index=False))
    ties=[]
    for left in ['early_pc','adult_pc','pc_interaction','trans']:
        for right in FILES:
            s=g[[left,right]].dropna()
            ties.append([left,right,len(s),spearmanr(s[left],s[right]).statistic])
    links=pd.DataFrame(ties,columns=['chromatin','rna','n','spearman'])
    print(links.round(4).to_string(index=False))
    tsv(stats,'age_rna_summary.tsv'); tsv(links,'age_rna_correlations.tsv')
    tsv(g.rename_axis('gene').reset_index(),'age_rna_by_gene.tsv')

def independent_controls(g,q):
    # Contrast magnitudes can share sample noise. To check their agreement in sign,
    # evaluate log ratios formed using disjoint sets of adult controls.
    common=g.dropna(subset=['adult','control_age'])
    a=q['control_age'].loc[common.index]
    young=a[[c for c in a if c.startswith('ctrl_young')]].mean(axis=1)
    adult=q['adult'].loc[common.index]
    mut=adult[[c for c in adult if c.startswith('mut')]].mean(axis=1)
    c=[k for k in adult if k.startswith('ctrl')]
    for col in c:
        alt='ctrl_adult'+col.removeprefix('ctrl')
        ok=(adult[col]>0)&(a[alt]>0)
        ratio=a.loc[ok,alt]/adult.loc[ok,col]
        print(col,'control workbook scaling span',ratio.min(),ratio.max())
        assert ratio.std()<1e-6
    results=[]
    for use in combinations(c,3):
        other=[k for k in c if k not in use]
        dev=np.log2((a[['ctrl_adult'+k.removeprefix('ctrl') for k in use]].mean(axis=1)+1)/(young+1))
        geno=np.log2((mut+1)/(adult[other].mean(axis=1)+1))
        for label,ix in [('all',np.ones(len(common),bool)),('higher',common['class'].eq('higher'))]:
            results.append([label,','.join(use),','.join(other),int(np.sum(ix)),(dev[ix]<0).sum(),
                            (geno[ix]>0).sum(),((dev[ix]<0)&(geno[ix]>0)).sum(),
                            spearmanr(dev[ix],geno[ix]).statistic,spearmanr(dev[ix],common.loc[ix,'adult_pc']).statistic])
    res=pd.DataFrame(results,columns=['cohort','ctrl_dev','ctrl_genotype','n','decreasing','up_mutant',
                                      'decreasing_up_mutant','rho_dev_genotype','rho_dev_PC1'])
    print(res.groupby('cohort')[['n','decreasing','up_mutant','decreasing_up_mutant','rho_dev_genotype','rho_dev_PC1']].agg(['min','median','max']).to_string())
    tsv(res,'age_rna_disjoint.tsv')

def main():
    info(); d,q=inputs(); g=gene_table(d); contrast_table(g,d); independent_controls(g,q)
    file_index([RDIR/(stem+'.tsv') for stem in FILES.values()],'age_rna_files.tsv')
if __name__=='__main__': main()
