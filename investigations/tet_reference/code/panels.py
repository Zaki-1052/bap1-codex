# investigations/tet_reference/code/panels.py
"""Purkinje developmental ATAC, cross-lineage regulatory and RNA panels."""
from grid import *
import bioframe as bf
import tarfile
from regions import clean
U=W/'downloads/tet_reference'
DEV=T.parent/'development/results'
I=T.parent

def expressed():
    # Public GEO names and supplement symbols, independent of our CpG comparisons.
    metadata=read(DEV/'GSE166423_samples.tsv').query("library_strategy=='RNA-Seq'")
    counts={}
    with tarfile.open(W/'downloads/geo/GSE166423_RAW.tar') as archive:
        for ent in archive:
            sample=ent.name.split('_')[0]
            assert sample in metadata['sample'].values
            series=pd.read_csv(archive.extractfile(ent),sep='\t',header=None,names=['name',sample],index_col=0,compression='gzip',na_filter=False)[sample]
            assert series.index.is_unique and (series>=0).all()
            counts[sample]=series.loc[~series.index.str.startswith('__')]
    raw=pd.DataFrame(counts)
    print('RNA input',raw.shape,raw.isna().sum(),raw.sum())
    cpm=raw/raw.sum()*1e6
    print(np.log2(cpm+1).corr(method='spearman').round(2))
    out=cpm.copy()
    for age,g in zip(['pc0','pc7','pc56','pcTK','pcFL'],[35,37,39,73,75]):
        r=cpm[[f'GSM50709{i}' for i in [g,g+1]]]
        out[age]=r.mean(axis=1,skipna=False)
        out[age+'_min']=r.min(axis=1,skipna=False)
    out['pc_flox_diff']=np.log2((out.pcTK+.5)/(out.pcFL+.5))
    out['pc_develop']=np.log2((out.pc56+.5)/(out.pc7+.5))
    supp=pd.read_excel(U/'supp3.xlsx').set_index('SYMBOL')
    out['supp3_lfc']=supp.log2FoldChange
    out['supp3_fdr']=supp.padj
    print('published vs deposited fold changes',out.pc_flox_diff.corr(out.supp3_lfc,method='spearman'),len(supp),out.supp3_lfc.count())
    print(out.loc[['Tet1','Tet2','Tet3','Calb1','Gpr63','Grid2','Fbxw11']].to_string())
    out.index.name='name'
    write(out.reset_index(),O/'pc_rna.tsv.gz')
    return out

def genes():
    g=read(OUT/'genes.tsv.gz').query("gene_type=='protein_coding' and not ambiguous_symbol").copy()
    assert g.name.is_unique
    g=g.merge(expressed(),on='name',how='left',validate='one_to_one')
    ref=read(I/'perturbation_rna/results/sepp_gene_reference.tsv.gz')
    for nm,col in [('gc7','P7'),('gc14','P14'),('gc56','adult')]:
        g[nm]=g.ensembl.map(ref.set_index('gid')[col+'_GC_defined_mean_gc_cpm'])
    g['gc_develop']=np.log2((g.gc56+.5)/(g.gc14+.5))
    for age in ['adult','p12']:
        effect=read(I/f'rna/tables/salmon_{age}_adjusted_genes.tsv').set_index('gene_id_unversioned')
        k=g.ensembl.map(effect.chrom)==g.chrom
        g[age+'_RNA']=g.ensembl.map(effect.log2FoldChange).where(k)
    panel=read(I/'long_genes/results/lab100_genes.tsv.gz',usecols=['gid','panel','main','chrom','start','end'])
    g['panel']=g.ensembl.map(panel.query('main').set_index('gid').panel)
    pm=panel.set_index('gid')
    g['same_span']=g.ensembl.map(pm.start).eq(g.start)&g.ensembl.map(pm.end).eq(g.end)&g.ensembl.map(pm.chrom).eq(g.chrom)
    g['length']=g.end-g.start
    print('annotations',g.shape,g.panel.value_counts(),pd.crosstab(g.panel,g.same_span))
    print(g[['gc56','pc56','supp3_lfc','adult_RNA']].describe())
    g['segment']='body'
    d=pd.read_excel(U/'supp2.xlsx').rename(columns={'Chr':'chrom','Start':'start','End':'end','Gene Name':'name'})
    d=clean(d.query("chrom in @AUTO").copy())
    d['segment']='DMV'
    d['center']=(d.start+d.end)//2
    return pd.concat([g,d],ignore_index=True)

def peaks():
    refs={a:[bed(one(B,f'*{tag}*Rep{r}*.broadPeak')).query('chrom in @AUTO') for r in [1,2]] for a,tag in zip(['pc0','pc7','pc56'],['P0','P7','Adult'])}
    picks=[]
    for a in ['pc56','pc0']:
        x=bf.overlap(*refs[a],how='inner',return_overlap=True)
        z=x[['chrom','overlap_start','overlap_end']].copy()
        z.columns=COLUMNS
        z['width']=z.end-z.start
        z['center']=(z.start+z.end-1)//2
        assert (z.width>0).all() and not z.duplicated(['chrom','center']).any()
        picks.append(z.assign(source=a))
    z=clean(pd.concat(picks,ignore_index=True))
    z=z[z.clean].copy()
    z['category']='candidate'
    frank=read(DEV/'frank_sites.tsv.gz').query("distal and clean and ac_class in ['Early','Late']")
    print('Frank',frank.ac_class.value_counts())
    panels=pd.read_parquet(I/'nuclear/results/lineage_timing_groups.parquet',filters=[('score','=','timing'),('stratified_by','=','ctrl8')]).query('group!=0')
    atac=read(OUT/'atac.tsv.gz').query('clean and valid_summit')
    z=pd.concat([z,frank.assign(category=frank.ac_class.str.lower(),source='frank'),panels.assign(category=panels.group.map({1:'late',-1:'early'}),source='gc'),atac.assign(category=atac.direction,source='atac')],ignore_index=True)[['source','chrom','center','width','category']]
    z.center=z.center.astype(int)
    point=z.assign(start=z.center,end=z.center+1)
    z=clean(point,2000)
    z=z[z.clean].copy()
    print('clean',pd.crosstab(z.source,z.category))
    for a,peaks in refs.items():
        z[a]=sum(overlap_mask(z,rep).astype(int) for rep in peaks)
    for a in ['pc56','pc0']:
        assert z.loc[z.source==a,a].eq(2).all()
    broad=z.assign(start=z.center-2000,end=z.center+2001)
    core=z.assign(start=z.center-200,end=z.center+201)
    z['cgi']=overlap_mask(core,read(OUT/'islands.tsv.gz'))
    tss=read(OUT/'genes.tsv.gz')
    tss=tss.assign(start=tss.tss,end=tss.tss+1)
    z['distal']=(~z.cgi)&~overlap_mask(broad,tss)
    z['pc_hist']=np.select([(z.pc0==0)&(z.pc56==2),(z.pc0==2)&(z.pc56==0),(z.pc0==2)&(z.pc56==2),(z.pc0==0)&(z.pc56==0)],['late','early','both','neither'],default='mixed')
    z=z[(z.source!='pc0')|(z.pc_hist=='early')].copy()
    z.loc[z.source.str.startswith('pc'),'category']=z.pc_hist
    z.loc[z.source.str.startswith('pc'),'source']='pc'
    print(pd.crosstab([z.source,z.category],z.pc_hist),pd.crosstab(z[z.source=='pc'].category,z.pc7))
    z=z.sort_values(['source','chrom','center'])
    by=z.groupby(['source','chrom'])
    z['isolated']=by.center.diff().fillna(1e9).gt(4000)&by.center.diff(-1).abs().fillna(1e9).gt(4000)
    return z.drop(columns=['start','end']).reset_index(drop=True)

if __name__=='__main__':
    print('bioframe',bf.__version__)
    write(genes(),O/'gene_regions.tsv.gz')
    write(peaks(),O/'elements.tsv.gz')
