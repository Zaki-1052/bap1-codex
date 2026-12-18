# investigations/development/code/zic_anchors.py
"""Fix the mm10 Zic anchor panel solely from published Minto et al. in-vivo peaks."""
from public_peaks import OUTD,LARGE
from external import *
from regions import genes,normalize,distance_to_nearest,clean

ZDIR=LARGE/"zic"
def parse_class(s):
    if pd.isnull(s):
        return "absent"
    u=set(t.strip() for t in s.split(","))
    if not u<={"Early","Late","Static","NA"}: raise ValueError(s)
    return next(iter(u)) if len(u)==1 and "NA" not in u else "mixed"

def prepare():
    x=read(LARGE/"minto_2_0.tsv.gz")
    fields=["Chr","Start","End","Label","Size","Avg Norm Reads (Early)","Avg Norm Reads (Late)",
            "Sig Label (DNAse)","Sig Label (H3K27ac)","Zic Motif Category"]
    x=x[fields].drop_duplicates()
    x.columns=[*COLUMNS,"zic_class","width","zic_p7","zic_p60","dhs_labels","ac_labels","motif"]
    assert (x.end-x.start==x.width).all() and len(x)==56941
    assert not x.duplicated(COLUMNS).any()
    print("initial labels",x.zic_class.value_counts(dropna=False))
    print("negative early-to-late",((x.zic_class=="Late") & (x.zic_p60<=x.zic_p7)).sum(),
          "positive early-to-late among Early",((x.zic_class=="Early") & (x.zic_p60>=x.zic_p7)).sum())
    x=x[x.chrom.isin(AUTO)&x.zic_class.notna()].reset_index(drop=True)
    x["center"]=(x.start+x.end)//2
    x["zic_key"]=x.chrom+":"+x.start.astype(str)+"-"+x.end.astype(str)
    x["dhs_class"]=x.dhs_labels.map(parse_class)
    x["ac_class"]=x.ac_labels.map(parse_class)
    x["zic_log_change"]=np.log2((x.zic_p60+1)/(x.zic_p7+1))
    x["zic_log_mean"]=np.log2((x.zic_p60+x.zic_p7)/2+1)
    g=genes()
    x["tss_dist"]=distance_to_nearest(x,g)
    win=x[COLUMNS].copy()
    win["start"]=x.center-200
    win["end"]=x.center+201
    x["cgi"]=overlap_mask(win,normalize(D/"modality/mm10/gencode.vM25.mouse.cpg_islands.annotation.bed.gz"))
    x["ctcf"]=overlap_mask(win,bed(M/"peaks/CTCF.bed"))
    x["ctcf_motif"]=overlap_mask(win,bed(M/"peaks/ctcf_motifs_mm10.bed"))
    x["distal"]=(x.tss_dist>2000)&~x.cgi
    x["active"]=x.ac_class.isin(["Late","Early","Static"])
    x["clean"]=clean(win,1800).clean & clean(x).clean
    write(x,OUTD/"zic_anchors.tsv.gz")
    print("clean, distal",pd.crosstab(x[x.clean].zic_class,x[x.clean].distal),flush=True)
    return x

if __name__=="__main__":
    x=prepare()
    quantify(x,ZDIR,dict(full=None,core=200,near=500,local=2000,regional=10000))
