# investigations/development/code/frank_anchors.py
"""Unperturbed, external chromatin reference. No input from a Bap1 assay determines the DHS set."""
from public_peaks import *
from regions import clean, normalize, genes, distance_to_nearest
from external import quantify

FDIR=LARGE/"frank"

def pooled_summits(peaks):
    # Pool both endpoint ages symmetrically. Retain compact summit clusters supported at either age.
    anchors=[]
    for name,x in peaks.items():
        if not name.startswith(("dhs_P7_","dhs_P60_")):continue
        a=x[x.chrom.isin(AUTO)]
        anchors.append(pd.DataFrame(dict(chrom=a.chrom,summit=a.summit,library=name,stage=name.split("_")[1])))
    x=pd.concat(anchors,ignore_index=True).sort_values(["chrom","summit"])
    x["cid"]=((x.chrom!=x.chrom.shift())|x.summit.diff().gt(200)).cumsum()
    clusters=x.groupby("cid",sort=True)
    y=clusters.agg(chrom=("chrom","first"),left=("summit","min"),right=("summit","max"),
                   center=("summit","median"),n=("summit","size"))
    by=x.groupby(["cid","stage"]).library.nunique().unstack(fill_value=0)
    y["P7_support"]=by.P7
    y["P60_support"]=by.P60
    y["center"]=np.floor(y.center).astype(int)
    print("total clusters",len(y),"consensus either age",(by.max(axis=1)>=2).sum(),
           "consensus clusters wider than 500",((by.max(axis=1)>=2)&((y.right-y.left)>500)).sum())
    y=y[(by.max(axis=1)>=2)&((y.right-y.left)<=500)].copy().reset_index(drop=True)
    return y

def endpoint(a,b):
    return np.select([(a>=2)&(b==0),(a==0)&(b>=2),(a>=2)&(b>=2),(a==0)&(b==0)],
                     ["Early","Late","Both","Neither"],default="Uncertain")

def assemble():
    peaks={}
    s=read(OUTD/"public_calls_sources.tsv")
    with tarfile.open(GEO/"GSE60731_RAW.tar","r:") as f:
        for item in s[s.source=="GSE60731"].itertuples():
            d=pd.read_csv(gzip.GzipFile(fileobj=f.extractfile(item.member)),header=None,sep="\t")
            q=d.iloc[:,:3].set_axis(COLUMNS,axis=1)
            if item.name.startswith("dhs_"):
                assert (d[9]>=0).all() and (d[9]<d[2]-d[1]).all()
                q=q.assign(summit=d[1]+d[9],strength=rankdata(d[6])/len(d))
            else:
                q=q.assign(strength=rankdata(d[4])/len(d))
            peaks[item.name]=q
    x=pooled_summits(peaks)
    fields={}
    for name,d in peaks.items():
        pct,_=overlap_strength(x,d)
        fields[name]=pct
    y=pd.concat([x,pd.DataFrame(fields)],axis=1)
    for key in ["dhs","ac","zic"]:
        y[key+"_class"]=endpoint(*[y.filter(regex=f"^{key}_{age}_r[1-3]$").gt(0).sum(axis=1) for age in ["P7","P60"]])
    y["culture_class"]=endpoint(*[y.filter(regex=f"^dhs_{tp}_r[1-3]$").gt(0).sum(axis=1) for tp in ["div0","div7"]])
    y["summit_class"]=endpoint(y.P7_support,y.P60_support)
    print(pd.crosstab(y.summit_class,y.dhs_class))
    print(pd.crosstab(y.ac_class,y.dhs_class))
    write(y,OUTD/"frank_mm9.tsv.gz",float_format="%.9g")

def annotate():
    mm9=read(OUTD/"frank_mm9.tsv.gz")
    maps=read(OUTD/"mm10_frank.tsv.gz")
    assert np.array_equal(mm9.center,maps.mm9_center) and np.array_equal(mm9.chrom,maps.mm9_chrom)
    y=pd.concat([mm9.drop(columns=["center","chrom"]),maps],axis=1)
    z=y[y.ok401.eq(True)&y.chrom.isin(AUTO)].copy().reset_index(drop=True)
    z["center"]=z.center.astype(int)
    z["start"]=z.center-200
    z["end"]=z.center+201
    z=clean(z,1800)
    z["tss_dist"]=distance_to_nearest(z,genes())
    z["cgi"]=overlap_mask(z,normalize(D/"modality/mm10/gencode.vM25.mouse.cpg_islands.annotation.bed.gz"))
    z["ctcf"]=overlap_mask(z,bed(M/"peaks/CTCF.bed"))
    z["ctcf_motif"]=overlap_mask(z,bed(M/"peaks/ctcf_motifs_mm10.bed"))
    z["distal"]=(z.tss_dist>2000)&~z.cgi
    z["isolated"]=False
    for chrom,ix in z.groupby("chrom").indices.items():
        order=ix[np.argsort(z.center.values[ix])]
        d=np.diff(z.center.to_numpy()[order])
        z.loc[order,"isolated"]=(np.r_[np.inf,d]>4000)&(np.r_[d,np.inf]>4000)
    zic=read(OUTD/"zic_anchors.tsv.gz")
    z["any_zic"]=overlap_mask(z,zic)
    z["no_zic"]=(~z.any_zic)&z.zic_class.eq("Neither")
    print("Unique, lifted",len(z),z.duplicated(["chrom","center"]).sum(),flush=True)
    assert not z.duplicated(["chrom","center"]).any()
    write(z,OUTD/"frank_sites.tsv.gz",float_format="%.9g")
    quantify(z,FDIR,dict(core=200,near=500,local=2000,regional=10000),workers=6)

if __name__=="__main__":
    if sys.argv[1]=="assemble":
        assemble()
    elif sys.argv[1]=="annotate":
        annotate()
    else:
        raise ValueError(sys.argv[1])
