# research/code/core/regions.py
"""Fixed region universes and spatial annotations on mm10, zero-based half-open."""
import gzip
import re
from common import *

sources={}
def source(f):
    sources[str(f)]=hash_file(f)
    return f

def normalize(path):
    x=read(source(path),dtype={"Chromosome":str}).rename(columns={"Chromosome":"chrom","Start":"start","End":"end","Name":"name"})
    x["chrom"]="chr"+x.chrom
    return x[x.chrom.isin(AUTO)].copy().reset_index(drop=True)

def genes():
    f=source(M/"abc/reference/gencode.vM25.annotation.gtf.gz")
    rows=[]
    with gzip.open(f,"rt") as h:
        for line in h:
            if line.startswith("#"):
                continue
            chrom,_,feature,a,b,_,strand,_,attr=line.rstrip().split("\t")
            if chrom not in AUTO or feature!="gene":
                continue
            meta=dict(re.findall(r'(\w+) "([^"]+)"',attr))
            rows.append([chrom,int(a)-1,int(b),meta["gene_id"],meta["gene_name"],strand,meta["gene_type"]])
    g=pd.DataFrame(rows,columns=[*COLUMNS,"gene_id","name","strand","gene_type"])
    assert g.gene_id.is_unique
    g["tss"]=np.where(g.strand=="+",g.start,g.end-1)
    g["ensembl"]=g.gene_id.str.split(".").str[0]
    g["center"]=(g.start+g.end)//2
    g["ambiguous_symbol"]=g.name.duplicated(keep=False)
    g["in_evoC"]=False
    g["evoC_end"]=np.nan
    # MM10 annotation supplied with modality uses the GTF end minus one in this cohort.
    ann=normalize(D/"modality/mm10/gencode.vM25.mouse.genes.annotation.bed.gz")
    cmp=ann.merge(g.reset_index(),on=["chrom","start","name"],how="left",suffixes=("_x","_y"))
    print("GTF match by name, chrom and start",len(ann),len(cmp),cmp.gene_id.notna().sum(),flush=True)
    print((cmp.end_x-cmp.end_y).value_counts(dropna=False).head(),flush=True)
    cmp=cmp[cmp.end_x==cmp.end_y-1]
    assert cmp["index"].is_unique
    g.loc[cmp["index"],"in_evoC"]=True
    g.loc[cmp["index"],"evoC_end"]=cmp.end_x.values
    print(g[g.in_evoC].gene_type.value_counts(),flush=True)
    if len(cmp)<0.98*len(ann):
        raise ValueError("Check annotation release mismatch")
    return g

def clean(df,window=0):
    df=df.copy()
    mask=df[COLUMNS].copy()
    mask["start"]-=window
    mask["end"]+=window
    for k,b in blacklists().items():
        df[k]=overlap_mask(mask,b)
    df["clean"]=~(df.cre|df.artifact)
    return df

def peaks(mark):
    adult_db=M/"peaks/diffbind"
    if mark=="ring":
        f=one(L/"workdir/DPA/fin_forfigures/260929_adult_Ring1B_3rep","*diffbind_results_ap.txt")
    else:
        prefix=dict(atac="ATAC_allATAC",ub="K119ub",ac="K27ac",me3="K27me3")[mark]
        f=adult_db/f"{prefix}_diffbind_results_summit_appended_ap.txt"
    p=read(source(f))
    assert (p.Peak_End-p.Peak_Start+1==p.width).all()
    p=p[p.Peak_Chr.isin(AUTO)].copy()
    p["chrom"]=p.Peak_Chr
    p["start"]=p.Peak_Start-1
    p["end"]=p.Peak_End
    p["source_row"]=p.index+1
    p["direction"]=np.select([p.FDR.gt(.05)|p.FDR.eq(.05),p.Fold.gt(0),p.Fold.lt(0)],["other","gain","loss"],default="unclassified")
    assert ((p.FDR>=.05)|((p.Conc_mut-p.Conc_ctrl)*p.Fold>0)).all()
    p["center"]=((p.Summit_Start+p.Summit_End)//2-1)
    p["valid_summit"]=(p.Summit_Chr==p.chrom)&(p.start<=p.center)&(p.end>p.center)&((p.Summit_End-p.Summit_Start)==400)
    p["center"]=np.where(p.valid_summit,p.center,-1).astype(int)
    p["valid_summit"]&=~p.duplicated(["chrom","center"],keep=False)
    p=clean(p).reset_index(drop=True)
    print(mark,len(p),p.direction.value_counts().to_dict(),"valid summit",p.valid_summit.sum(),"clean",p.clean.sum(),flush=True)
    return p[[*COLUMNS,"center","source_row","width","valid_summit","Conc","Conc_mut","Conc_ctrl","Fold","FDR","direction","cre","artifact","clean"]]

def pc1(age):
    f=source(L/f"hic/Homer_ref/{age}_compartments.txt")
    x=read(f,usecols=[1,2,3,19,20,21,22,23,24,25,27])
    assert list(x.columns[:3])==["seqnames","start","end"]
    expected=[f"{grp}_M{i}" for grp in ["ctrl","mut"] for i in range(1,4)]
    assert all("/"+s+"/" in name for s,name in zip(expected,x.columns[3:9]))
    x.columns=[*COLUMNS,*expected,"difference","padj"]
    x=x[x.chrom.isin(AUTO)].copy()
    assert not x.duplicated(["chrom","start"]).any() and (x.start%25000==0).all()
    x["wt"]=x[expected[:3]].mean(axis=1,skipna=False)
    x["mutant"]=x[expected[3:]].mean(axis=1,skipna=False)
    print(age,"PC1",len(x),"na",x.isna().sum().to_dict(),"diff discrepancy",np.nanquantile(abs(x.mutant-x.wt-x.difference),[.5,.95,1]),flush=True)
    x["delta"]=x.mutant-x.wt
    return clean(x)

def distance_to_nearest(df,tss):
    dist=np.full(len(df),np.inf)
    for chrom,idx in df.groupby("chrom").indices.items():
        ref=np.sort(tss.loc[tss.chrom==chrom,"tss"].to_numpy())
        assert len(ref)>0
        pos=df.iloc[idx].center.to_numpy()
        j=np.searchsorted(ref,pos)
        dist[idx]=np.minimum(abs(pos-ref[np.maximum(j-1,0)]),abs(pos-ref[np.minimum(j,len(ref)-1)]))
    return dist.astype(int)

def center_window(p,width):
    assert width>0
    x=p.copy()
    x["start"]=x.center-width//2
    x["end"]=x.start+width
    return x

def main():
    g=genes()
    pcg=g[g.gene_type=="protein_coding"].copy()
    pcreg=clean(pcg).reset_index(drop=True)
    pcreg["overlapping_gene"]=False
    for c,i in pcreg.groupby("chrom").indices.items():
        t=pcreg.iloc[i]
        n=np.searchsorted(np.sort(t.start),t.end,"left")-np.searchsorted(np.sort(t.end),t.start,"right")
        pcreg.loc[i,"overlapping_gene"]=n>1
    write(pcreg,OUT/"genes.tsv.gz")
    cgi=normalize(D/"modality/mm10/gencode.vM25.mouse.cpg_islands.annotation.bed.gz")
    cgi["center"]=(cgi.start+cgi.end)//2
    write(clean(cgi),OUT/"islands.tsv.gz")
    for age in ["P13","adult"]:
        write(pc1(age),OUT/f"{age}_pc1.tsv.gz")
    refs=dict(peak_ctrl_ac=M/"peaks/intersect/P60_K27ac_ctrl_intersect.bed",
              peak_ctrl_atac=M/"peaks/atac_seq/consensus_control.bed",
              ctcf_peak=M/"peaks/CTCF.bed",
              ctcf_motif=M/"peaks/ctcf_motifs_mm10.bed",
              wt_active_enh=one(G,"*EmissionState12-activeenhancer.bed"),
              wt_active_prom=one(G,"*EmissionState12-activepromoter.bed"),
              wt_biv=one(G,"*EmissionState3-bivalent.bed"),
              wt_poly=one(G,"*EmissionState2-facultativeheterochromatin.bed"))
    annotations={k:bed(source(f)) for k,f in refs.items()}
    annotations.update(dict(cgi=cgi,protein_body=pcreg))
    for f in [M/"tads/cre_artifact_blacklist.bed", M/"abc/reference/mm10_merged_blacklist.bed"]:
        source(f)
    for mark in ["ub","atac","me3","ac","ring"]:
        p=peaks(mark)
        p["any_body"]=overlap_mask(p,pcreg)
        p["any_island"]=overlap_mask(p,cgi)
        q=center_window(p,401)
        for name,a in annotations.items():
            p[name]=overlap_mask(q,a)&p.valid_summit
        p["tss_dist"]=np.where(p.valid_summit,distance_to_nearest(p,g),-1)
        p["tss_dist_coding"]=np.where(p.valid_summit,distance_to_nearest(p,pcreg),-1)
        write(p,OUT/f"{mark}.tsv.gz")
    write(pd.DataFrame(sources.items(),columns=["path","sha256"]),OUT/"region_sources.tsv")

if __name__=="__main__":
    main()
