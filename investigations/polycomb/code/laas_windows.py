# investigations/polycomb/code/laas_windows.py
"""Use identical 4 kb windows across CUT&RUN, ChIP, and normal cerebellar exposure groups."""
from specificity import class_genes,group_sites
from specificity_panel import *
from measure import BASE
import argparse,re,json

PUBLIC=RET/'matlik'
def trap_scores():
    counts=pd.read_csv(FOLDER/'GSE223486_RNAseq_counts.csv.gz')
    assert counts.geneID.is_unique
    src=W/'retained/rna/reference/Mus_musculus_gene_info.gz'
    ref=read(src,usecols=['#tax_id','GeneID','Symbol','dbXrefs'])
    print("species",ref["#tax_id"].value_counts().to_dict())
    ref=ref[ref["#tax_id"]==10090].copy()
    assert (ref['#tax_id']==10090).all()
    print('gene info',hash_file(src))
    mapping=ref.dbXrefs.str.extractall('(ENSMUSG[0-9]+)').reset_index(level=1,drop=True).rename(columns={0:'ensembl'})
    matched=mapping.join(ref[['GeneID','Symbol']]).drop_duplicates()
    unique=matched[~matched.ensembl.duplicated(False)&~matched.GeneID.duplicated(False)].copy()
    print('complete numeric identifiers',len(counts),'unique public Ensembl links',len(unique),'present',counts.geneID.isin(unique.GeneID).sum())
    for group,n in [('P7_Math1',4),('P7_Neurod1',5),('P21_Neurod1',5)]:
        cols=[k for k in counts if k.startswith(group+'_TRAP_rep')]
        assert len(cols)==n and counts[cols].min().min()>=0
        counts[group]=(counts[cols]/counts[cols].sum(axis=0)*1e6).mean(axis=1)
    y=counts[['geneID','P7_Math1','P7_Neurod1','P21_Neurod1']].merge(unique,left_on='geneID',right_on='GeneID',validate='one_to_one')
    return y.set_index('ensembl',verify_integrity=True)

def anchors():
    x=pd.read_parquet(FOLDER/'regions.parquet',use_threads=False)
    g=x[x.region.eq('gene')].copy()
    # Select the same highly expressed gene bodies as the primary gene diagnostic.
    focus=class_genes(g)['high_alone']
    geneset=g[g.landmark.isin(focus)&g.part.isin(['body2','body9'])].copy()
    assert len(geneset)==270
    te=trap_scores()
    gene_cols=['P7_Math1','P7_Neurod1','P21_Neurod1']
    for k in gene_cols:geneset[k]=te[k].reindex(geneset.ensembl).to_numpy()
    geneset['constitutive']=geneset[gene_cols].ge(5).all(axis=1)
    print('common expression reference genes',geneset.constitutive.sum()//2)
    assert geneset.constitutive.sum()>=40
    q=x[x.region.eq('reference')].copy()
    a=read(TAB/'joint_sites_all.tsv.gz')
    a['region']='ub';a['part']='center'
    fields=['landmark','chrom','center','region','part']
    d=pd.concat([q[fields],geneset[fields+['constitutive','name','wb_ctrl','ensembl',*gene_cols]],a[fields]],ignore_index=True)
    d['start']=(d.center+500)//1000*1000-2000
    d['end']=d.start+4000
    d['midpoint']=d.start+2000
    d['clean']=clean(d).clean&~overlap_mask(d,bed(GAPS))
    d['gene_free']=~overlap_mask(d,genes())
    d['acetylated']=np.logical_or.reduce([overlap_mask(d,bed(PATHS[k])) for k in ['normal_ac','epi_ac','epi_ac_mut']])
    d=attach_rna(d)
    # Exclude all primary windows from the candidate negative reference.
    d['overlaps_ub']=overlap_mask(d,d[d.region=='ub'])
    d['quiet']=d.region.eq('reference')&d.clean&d.gene_free&~d.acetylated&~d.overlaps_ub&d.n_read_max.eq(0)
    d['active3prime']=d.region.eq('gene')&d.part.eq('body9')&d.constitutive.eq(True)&d.clean
    d['active5prime']=d.region.eq('gene')&d.part.eq('body2')&d.constitutive.eq(True)&d.clean
    assert d.active3prime.sum()==d.active5prime.sum()
    print('matched 4 kb regions',len(d),'quiet',d.quiet.sum(),'active 3 prime',d.active3prime.sum())
    return d

def score_grid(d):
    m=np.empty((len(d),len(NAMES)),dtype='float32')
    for chrom,idx in d.groupby('chrom').indices.items():
        ref=pd.read_parquet(BASE/'tiles'/(chrom+'.parquet'),columns=COLUMNS+NAMES,use_threads=False)
        ids=d.start.to_numpy()[idx,None]//1000+np.arange(4)
        assert np.array_equal(ref.start.to_numpy()[ids[:,0]],d.start.to_numpy()[idx])
        assert np.array_equal(ref.end.to_numpy()[ids[:,-1]],d.end.to_numpy()[idx])
        m[idx]=ref[NAMES].to_numpy()[ids].mean(axis=1)
    assert np.isfinite(m).all()
    return pd.concat([d,pd.DataFrame(m,columns=NAMES)],axis=1)

def add_tracks(d,selected):
    scored={}
    for sample in selected:
        f=PUBLIC/(sample+'.npz')
        stats=json.loads((PUBLIC/(sample+'.json')).read_text())
        assert hash_file(f)==stats['product_sha']
        values=np.zeros(len(d),dtype='float64')
        with np.load(f) as z:
            for chrom,idx in d.groupby('chrom').indices.items():
                ids=d.start.to_numpy()[idx,None]//1000+np.arange(4)
                values[idx]=z[chrom][ids].mean(axis=1)
        assert np.isfinite(values).all() and values.min()>=0 and stats['mean']>0
        scored[sample]=values/stats['mean']
    return pd.concat([d,pd.DataFrame(scored)],axis=1)

def main():
    d=score_grid(anchors())
    q=read(TAB/'matlik_tracks.tsv')
    v=q[q.age.isin(['P7','P21'])]
    assert len(v)==18
    d=add_tracks(d,v.gsm)
    d.to_parquet(FOLDER/'public_windows.parquet',index=False,compression='zstd')
    print('public panel',hash_file(FOLDER/'public_windows.parquet'))
if __name__=='__main__':main()
