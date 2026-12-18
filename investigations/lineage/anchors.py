# investigations/lineage/anchors.py
"""Independent normal cell-state markers, robust CRE universe and reference library profiles."""
from reference import *
from external import quantify
from regions import clean,distance_to_nearest
import argparse

OUTPUT=LV/'loci'
LINEAGE=['GCP_prenatal','GC_diff_prenatal','GCP_postnatal','GC_diff_P4P7','GC_mature_P4P7','GC_diff_P14','GC_mature_P14','GC_mature_P63']
PRIMARY=LINEAGE[2:]
# For the first three groups the original label pooled postnatal states. Inspect the actual source ages.
AGE=['P04','P07','P14','P63']
POST_BASE=["GCP_postnatal","GC_diff_P4P7","GC_mature_P4P7"]
REFERENCE=[(age,label) for age in ["P04","P07"] for label in POST_BASE]+[
                ("P14","GC_diff_P14"),("P14","GC_mature_P14"),("P63","GC_mature_P63")]
RENAME={"Chr":"chrom","Start":"start","End":"end","Broad genomic class":"annotation","Target gene":"target",
        "Diff. accessible in cell type":"ref_type","Diff. accessible-padj":"ref_fdr","Diff. accessible-Log2FC":"ref_log2FC",
        "Granule cell diff. cluster":"gc_trajectory","Purkinje cell diff. cluster":"pc_trajectory",
        "Interneuron diff. cluster":"in_trajectory","Dynamic in N neurons":"n_dynamic",
        "Global CRE cluster":"global_cluster","Minimum age":"age_mya","phastCons (vertebrates)":"phastCons"}
def metadata():
    x=read(WD/'Mouse_Cereb_ATAC_CRE_info.txt',usecols=['peak','Robust',*RENAME],low_memory=False).rename(columns=RENAME)
    assert x.peak.is_unique and len(x)==261642 and x.Robust.all()
    assert (x.chrom+'_'+x.start.astype(str)+'_'+x.end.astype(str)==x.peak).all()
    # The published key directly concatenates seqnames / start / end from ArchR GRanges.
    x['order']=x.index
    x.start-=1
    assert (x.end-x.start==501).all()
    x['center']=x.start+250
    assert x.ref_type.notna().sum()==50815 and x.ref_type.notna().equals(x.ref_fdr.notna())
    selected=x[x.ref_type.notna()]
    assert selected.ref_fdr.max()<.01 and selected.ref_log2FC.min()>=3-1e-6
    print("rounding to 3 in released file",selected.ref_log2FC.eq(3).sum())
    x=x[x.chrom.isin(AUTO)].copy().reset_index(drop=True)
    assert (x.center>10000).all() and (x.center+10001<=x.chrom.map(LENGTHS)).all()
    x=clean(x,1750) # ±2 kb centered.
    genes=read(OUT/'genes.tsv.gz')
    x['tss_distance']=distance_to_nearest(x,genes)
    x['cgi']=overlap_mask(x,read(OUT/'islands.tsv.gz'))
    x['distal']=x.tss_distance.gt(2000)&~x.cgi
    x['published_distal']=x.annotation.isin(['Intergenic','Intronic'])
    x['primary']=x.clean&x.distal&x.published_distal
    x['external_ctcf']=overlap_mask(x,bed(M/"peaks/CTCF.bed"))
    # A deliberately disjoint check against the earlier Frank set, including weak detections there.
    frank=pd.read_parquet(W/'retained/development/frank/anchors.parquet',columns=['chrom','start','end','center','distal','clean','ac_class'])
    all_frank=frank.assign(start=frank.center-2000,end=frank.center+2001)
    main_frank=all_frank[frank.clean & frank.distal & frank.ac_class.isin(["Early","Late"])]
    x['separate_frank']=~overlap_mask(x.assign(start=x.center-2000,end=x.center+2001),main_frank)
    x['no_frank_peak']=~overlap_mask(x,frank)
    print(x.groupby("ref_type").agg(n=("peak","size"),primary=("primary","sum"),independent=("separate_frank","sum")).to_string(),flush=True)
    write(x,OUTL/"cre_coordinates.tsv.gz",float_format="%.9g")
    return x

def ref_libs():
    z=read(LV/'samples.tsv')
    n=261642
    k=np.memmap(LV/'counts.i4',mode='r',dtype='<i4',shape=(len(z),n))
    assert (LV/'counts.i4').stat().st_size==len(z)*n*4
    assert np.array_equal(np.sum(k,axis=1,dtype='i8'),z.access_counts)
    assert z.key_id.is_unique and z.n.sum()==91922
    return z,k

def summarise(x):
    z,k=ref_libs()
    wanted=[]
    for age,ct in REFERENCE:
        g=z[z.Dev_stage.eq(age)&z.Cell_type.eq(ct)]
        assert len(g)==2 and set(g.Sex)=={'F','M'} and g.n.min()>=50,(age,ct,g)
        wanted.extend(g.index.tolist())
    chosen=z.loc[wanted].copy()
    write(z,OUTL/'source_libraries.tsv')
    cpm=k[wanted].T*1e6/chosen.access_counts.to_numpy()
    assert np.allclose(cpm.sum(0),1e6)
    full=pd.DataFrame(cpm[x.order],columns=chosen.key_id)
    full.insert(0,'order',x.order)
    full.to_parquet(LV/'gc_cpm.parquet',index=False,compression='zstd')
    means=[]
    for label,g in x[x.primary&x.ref_type.isin(LINEAGE)].groupby('ref_type'):
        counts=k[:,g.order.to_numpy()].sum(1)
        means.append(z.assign(tag=label,loci=len(g),counts=counts,cpm_per_locus=counts*1e6/z.access_counts/len(g)))
    table=pd.concat(means,ignore_index=True)
    write(table,OUTL/'external_activity.tsv.gz')
    u=table[table.key_id.isin(chosen.key_id)]
    print(u.pivot(index='tag',columns='key_id',values='cpm_per_locus').loc[LINEAGE,chosen.key_id].round(2).to_string(),flush=True)

if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("--phase",choices=['metadata','measure'],required=True)
    p.add_argument("--workers",type=int,default=3)
    args=p.parse_args()
    if args.phase=='metadata':
        x=metadata()
        summarise(x)
    else:
        x=read(OUTL/"cre_coordinates.tsv.gz",low_memory=False)
        quantify(x,OUTPUT,dict(core=200,near=500,local=2000,regional=10000),workers=args.workers)
