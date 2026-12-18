# research/code/core/track_catalog.py
"""Catalog the individual CUT&RUN and ATAC tracks, keeping ambiguous labels visible."""
from common import *
import re

def catalog():
    rows=[]
    def add(mark,age,condition,batch,replicate,f,notes="",role="primary"):
        name=f"{age}_{mark}_{condition}_{batch}_{replicate}"
        assert f.is_file(),f
        roots={"repos":P, "labplots":G, "labnorm":N,"data2":L}
        key=next(k for k,v in roots.items() if f.is_relative_to(v))
        rows.append(dict(track=name,stage=age,mark=mark,condition=condition,batch=batch,replicate=replicate,
                         role=role,note=notes,root=key,relative=str(f.relative_to(roots[key])),path=str(f),size=f.stat().st_size))
    for gt in ("ctrl","mut"):
        for mark,tag,n in [("ub","H2AK119ub",6),("ac","H3K27ac",5),("me3","H3K27me3",4),("atac","ATAC",6)]:
            label=gt.capitalize() if mark in ("ub","ac") else gt
            for i in range(1,n+1):
                add(mark,"adult",gt,"all",i,G/f"{tag}{label}{i}.bw","Numbered adult plotting track. Full batch identity unverified.")
        for mark,tag,n in [("z","H2AZ",5),("zac","H2AZac",6),("zub","H2AZub",6)]:
            for i in range(1,n+1):
                add(mark,"adult",gt,"all",i,Z/f"sorted_{tag}_{gt}_{i}_late_aligned_reads.bam_norm_rnorm.bw")
            for i in range(1,5):
                add(mark,"early",gt,"all",i,one(L/"genomewide_plots/H2Az_early_genotype_bws",f"*/sorted_{tag}_{gt}_{i}_early_aligned_reads.bam_norm_rnorm.bw"))
        for mark,offset in [("k36me2",0),("k36me3",13)]:
            for i in range(1,7):
                s=2*i-(gt=="ctrl")+offset
                f=one(N,f"sorted_260221*H3K36me{mark[-1]}_S{s}_*rnorm.bw")
                exceptional=mark=="k36me2" and s==8
                if exceptional:
                    assert "ctrl4_" in f.name
                    note="S8 labeled ctrl4 in filename, mut4 in normalized count matrix. Exclude pair 4 in main analysis."
                else:
                    assert f"{gt}{i}_" in f.name
                    note=""
                paired_exclude=mark=="k36me2" and i==4
                add(mark,"adult",gt,"main",i,f,note, "sensitivity" if paired_exclude else "primary")
        for i in range(1,4):
            s=2*i-(gt=="ctrl")
            add("ring","adult",gt,"main",i,one(N,f"sorted_260810_index_{s}_*{gt}_RING1B_*rnorm.bw"))
        for i,protocol in enumerate(["PCI","NEB"],1):
            add("ctcf","adult",gt,protocol,i,one(N,f"sorted_260417*{gt}{i}_CTCF_{protocol}_*rnorm.bw"),
                "One of each genotype by preparation, check signal quality before use.", "pilot")
        for age,age_name,batch,n in [("adult","P90","250724",2),("adult","adult","250917",5),
                                     ("P13","P13","260226",5),("P12","P12","260404",2),
                                     ("adult","adult","260404",1)]:
            for i in range(1,n+1):
                f=one(N,f"sorted_{batch}*_{age_name}_{gt}{i}_GST-MeCP2_*rnorm.bw")
                optional=age=="adult" and batch=="260404"
                add("gst",age,gt,batch,i,f,"Not in filtered adult DiffBind" if optional else "",
                    "sensitivity" if optional else "primary")
    for name in ["k119ub_p12_samples","p12_h3k27_samples"]:
        raw=read(E/f"data/{name}.tsv",comment="#")
        for r in raw.itertuples():
            mark={"H3K27ac":"ac","H3K27me3":"me3","H2AK119ub":"ub"}[getattr(r,"mark","H2AK119ub")]
            f=(P/"sdsc/bigwigs/k119ub" if mark=="ub" else P/"early-tp")/Path(r.bigwig).name
            add(mark,"P12",{"Control":"ctrl","Mutant":"mut"}[r.condition],r.batch,r.replicate,f,name+".tsv")
    for mark,tag in [("k4","H3K4me3"),("k27me1","H3K27me1")]:
        for gt in ("ctrl","mut"):
            add(mark,"adult",gt,"proxy",1,P/f"sdsc/bigwigs/{tag}{gt.capitalize()}.bw","Single file of uncertain replication","reference")
    for i in [1,2]:
        add("k4","P12","ctrl","ref",i,P/f"early-tp/H3K4me3CerebellumEarly{i}.bw","Control reference only","reference")
    x=pd.DataFrame(rows)
    assert x.track.is_unique and x.path.is_unique
    x=x.sort_values(["mark","stage","condition","batch","replicate"],key=lambda c:c.astype(str))
    return x.reset_index(drop=True)

def path_for(s):
    return {"repos":P, "labplots":G, "labnorm":N,"data2":L}[s.root]/s.relative

def tracks():
    x=read(R/"manifests/chromatin_tracks.tsv",dtype={"batch":str})
    assert x.track.is_unique
    return x

if __name__=="__main__":
    x=catalog()
    print(x.groupby(["mark","stage","role","condition"]).size().unstack())
    write(x,R/"manifests/chromatin_tracks.tsv")
    print(len(x),x["size"].sum()/1e9)
