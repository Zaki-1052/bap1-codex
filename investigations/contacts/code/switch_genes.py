# investigations/contacts/code/switch_genes.py
"""Separate genes with measured RNA declines from loci carrying a compartment transition."""
from common import *
from age_rna import inputs
from axis_table import ABCREF
from itertools import combinations
from scipy.stats import spearmanr

def labels():
    values,sheets=inputs()
    g=pd.read_csv(ABCREF/'genes.tsv.gz',sep='\t')
    p=pd.read_parquet(CACHE/'pc1_bins.parquet',use_threads=False)
    # The research gene TSS is the first transcribed base, including end-1 on minus strands.
    assert (g.tss==np.where(g.strand.eq('+'),g.start,g.end-1)).all()
    assert g.gene_type.eq('protein_coding').all()
    g=g.loc[~g.ambiguous_symbol&~g.name.duplicated(False)].copy()
    assert g.name.is_unique
    g['tss_bin']=g.tss//25000*25000
    pick=p[['chrom','start','clean','flip','both','never','held','in_A','P13_ctrl','adult_ctrl','P13_change',
            'adult_change','adult_mut','did']].rename(columns={'start':'tss_bin','clean':'bin_clean'})
    g=g.merge(pick,on=['chrom','tss_bin'],how='inner',validate='many_to_one')
    g=g.loc[g.clean&g.bin_clean].copy()
    g=g.merge(values,left_on='name',right_index=True,how='inner',validate='one_to_one')
    g=g.dropna(subset=['control_age','adult','control_age_padj','adult_padj'])
    g['gene']=g.name
    g['marked_AB']=g.both&g.flip
    original=pd.read_csv(OUT/'original_loci_check.tsv.gz',sep='\t')
    original=original.loc[original.log2FoldChange.notna()].copy()
    linked=original.merge(g[['chrom','gene','tss','tss_bin','marked_AB']],on=['chrom','gene'],how='left',
                          validate='many_to_one')
    linked['inside_100']=linked.tss.ge(linked.b100*100000)&linked.tss.lt((linked.b100+1)*100000)
    linked['within_flip']=linked.inside_100&linked.marked_AB.eq(True)
    linked['distance']=np.maximum(0.,np.maximum(linked.b100*100000-linked.tss,linked.tss-(linked.b100+1)*100000+1))
    tsv(linked,'switch_genes_annotation.tsv')
    print('linked',len(linked),linked.gene.nunique(),'mapped clean coding genes',linked.tss.notna().sum(),
          linked.dropna(subset=['tss']).gene.nunique(),'TSS in 100 kb',linked.inside_100.sum(),
          linked.loc[linked.inside_100].gene.nunique(),'TSS in marked flip',linked.within_flip.sum(),
          linked.loc[linked.within_flip].gene.nunique())
    return g,sheets,original

def groups(g):
    up=g.adult.gt(0)&g.adult_padj.lt(.05)
    down=g.adult.lt(0)&g.adult_padj.lt(.05)
    decline=g.control_age.lt(0)&g.control_age_padj.lt(.05)
    strong=decline&g.control_age.le(-1.)
    muted=g.control_age.lt(0)
    interaction=g.interaction.gt(0)&g.interaction_padj.lt(.05)
    return dict(up=up,down=down,decline=decline,strong_decline=strong,any_decline=muted,
                reversal=decline&up,interaction_positive=interaction,reversal_interaction=decline&up&interaction,
                lower=decline&down)

def summarize(q):
    labels=groups(q)
    result=[]
    for cohort,ix in [('all',q.adult.notna()),('young_A',q.P13_ctrl.gt(0)),
                 ('AB',q.flip),('AB_unmarked',q.never&q.flip),('AB_marked',q.marked_AB),
                 ('AB_marked_higher',q.marked_AB&q.held),('AB_marked_still_A',q.marked_AB&q.in_A),
                 ('AB_marked_rest',q.marked_AB&~q.held)]:
        for cond,t in [('any',q.adult.notna()),('decline',labels['decline']),('strong',labels['strong_decline'])]:
            m=ix&t
            s=q.loc[m]
            result.append([cohort,cond,len(s),len(s[['chrom','tss_bin']].drop_duplicates()),s.marked_AB.sum(),
                int((s.marked_AB&s.held).sum()),int((s.marked_AB&s.in_A).sum()),s.interaction_padj.notna().sum(),
                *[int(v[m].sum()) for v in labels.values()],s.adult.mean(),s.control_age.mean(),
                spearmanr(s.adult_change,s.adult).statistic if len(s)>4 else np.nan])
    columns=['cohort','development','genes','unique_bins','n_marked_AB','n_marked_higher','n_marked_A','n_interaction',
             *labels,'mean_mutant','mean_development','pc1_rho_rna']
    tab=pd.DataFrame(result,columns=columns)
    tsv(tab,'switch_genes_summary.tsv');print(tab.round(4).to_string(index=False))

def original_check(original):
    rows=[]
    for label,block in [('all',original),*list(original.groupby('grp'))]:
        u=(block.log2FoldChange>0)&block.padj.lt(.05)
        h=block.loc[~block.gene.duplicated()].copy()
        rows.append([label,len(block),u.sum(),h.gene.nunique(),int((h.log2FoldChange.gt(0)&h.padj.lt(.05)).sum()),
                     int((h.log2FoldChange.lt(0)&h.padj.lt(.05)).sum()),block.log2FoldChange.mean(),
                     h.log2FoldChange.mean()])
    t=pd.DataFrame(rows,columns=['group','rna_rows','up_rows','unique_genes','up_genes','down_genes','mean_weighted','mean_distinct'])
    tsv(t,'switch_original_genes.tsv');print(t.to_string(index=False))

def split(g,sheets):
    age=sheets['control_age']
    adult=sheets['adult']
    names=g.name
    young=[c for c in age if c.startswith('ctrl_young')]
    control=[c for c in adult if c.startswith('ctrl')]
    e=np.log2(age.loc[names,young].to_numpy()+1).mean(axis=1)
    rows=[]
    for subset in combinations(control,3):
        ids=sorted(set(control)-set(subset))
        a=[c.replace('ctrl','ctrl_adult') for c in subset]
        v=[c.replace('ctrl','mut') for c in ids]
        dev=np.log2(age.loc[names,a].to_numpy()+1).mean(axis=1)-e
        change=(np.log2(adult.loc[names,v].to_numpy()+1)-np.log2(adult.loc[names,ids].to_numpy()+1)).mean(axis=1)
        for key,ix in [('all',g.adult.notna()),('marked_AB',g.marked_AB),('higher',g.marked_AB&g.held),
                       ('still_A',g.marked_AB&g.in_A),('rest',g.marked_AB&~g.held),('unmarked_AB',g.never&g.flip)]:
            x,y=dev[ix],change[ix]
            rows.append([','.join(subset),key,len(x),int((x<0).sum()),int((y>0).sum()),int(((x<0)&(y>0)).sum()),
                int((x<=-1).sum()),int(((x<=-1)&(y>=.5)).sum()),spearmanr(x,y).statistic])
    res=pd.DataFrame(rows,columns=['controls_age','cohort','n','decline','increase','both','twofold_decline',
                                    'decline_1_and_increase_half','rho'])
    tsv(res,'switch_genes_splits.tsv')
    print(res.groupby('cohort')[['both','decline_1_and_increase_half','rho']].agg(['min','median','max']).round(4))

def main():
    info()
    d,sheets,o=labels()
    original_check(o)
    summarize(d);split(d,sheets)
    tsv(d,'switch_genes_all.tsv.gz')
if __name__=='__main__': main()
