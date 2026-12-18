# investigations/development/code/public_peaks.py
"""External peak detections in normal mouse cerebellum and cultured granule neurons."""
from list_geo import *
import tarfile,gzip
from scipy.stats import rankdata

OUTD=HERE/"results"
LARGE=W/"retained/development"
LARGE.mkdir(parents=True,exist_ok=True)
# IDs keyed to the GEO sample titles. Mneuron_5d files have d3 titles and protocols.
def exp(key,start,stages,n):
    return {f"GSM{start+i}":(key+"_"+t,i%n+1) for i,t in enumerate(np.repeat(stages,n))}

SAMPLE_MAP={
 "GSE60731":{
    **exp("dhs",1486381,["P7","P14","P60","div0","div3","div7","div7bdnf"],3),
    **exp("dhs",1486402,["heart","kidney","liver"],1),
    **exp("zic",1486431,["P7","P60"],2),
    **exp("ac",2257519,["P7","P60"],2)},
 "GSE212441":{
    **exp("me3",6532819,["div1","div3","div5","div7"],3),
    **exp("me3",6532843,["P7","P14","P60"],3),
    **exp("me3",6532852,["wt"],2),
    **exp("me3",6532854,["kdm6b"],3)}
}

def coordinates():
    m=read(OUTD/"mm9_coordinates.tsv.gz")
    assert not m.duplicated(["assay","row"]).any()
    m=m[m.ok401.eq(True)&m.mm9_chrom.isin(AUTO)].reset_index(drop=True)
    m.mm9_center=m.mm9_center.astype(int)
    return m

def overlap_strength(df,regions):
    """Max percentile of overlapping called peaks at position. A value of zero means no peak call."""
    x=df.center.to_numpy()
    strength=np.zeros(len(x),dtype=np.float32)
    near=np.zeros(len(x),dtype=bool)
    for chrom,ix in df.groupby("chrom").indices.items():
        r=regions[regions.chrom==chrom]
        a=r.start.to_numpy()
        b=r.end.to_numpy()
        s=r.strength.to_numpy()
        order=ix[np.argsort(x[ix])]
        l,h=np.searchsorted(x[order],[a,b])
        n=h-l
        if n.sum():
            i=np.repeat(np.arange(len(n)),n)
            j=order[np.arange(len(i))+(l-n.cumsum()+n)[i]]
            np.maximum.at(strength,j,s[i])
        near[ix]=overlaps(x[ix]-200,x[ix]+201,a,b)
    assert np.array_equal(strength>0,overlap_mask(df.assign(start=x,end=x+1),regions))
    return strength,near

def collect():
    anchor=coordinates()
    results=[];summary=[]
    for series,meta in SAMPLE_MAP.items():
        ids=read(OUTD/f"{series}_samples.tsv").set_index("sample")
        coords=anchor[["mm9_chrom","mm9_center"]].set_axis(["chrom","center"],axis=1) if series=="GSE60731" else anchor[["chrom","center"]]
        with tarfile.open(GEO/f"{series}_RAW.tar","r:") as f:
            files={item.name.split("_")[0]:item for item in f if item.isfile()}
            for acc,(group,rep) in meta.items():
                item=files[acc]
                x=pd.read_csv(gzip.GzipFile(fileobj=f.extractfile(item)),header=None,sep="\t")
                assert x.shape[1] in [5,9,10] and (x[2]>x[1]).all()
                # Published narrowPeak files contain rankable F-seq signal in column 7.
                v=x[6] if x.shape[1] in [9,10] else x[4]
                assert v.notna().all()
                r=x.iloc[:,:3].set_axis(COLUMNS,axis=1)
                r=r.assign(strength=rankdata(v)/len(x))
                center,near=overlap_strength(coords,r)
                key=f"{group}_r{rep}"
                results.append(pd.DataFrame({key:center,key+"_near":near}))
                summary.append(dict(name=key,accession=acc,title=ids.at[acc,"title"],source=series,member=item.name,
                             build="mm9" if series=="GSE60731" else "mm10",n=len(x),n_chr=r.chrom.nunique(),
                             median_width=(r.end-r.start).median(),center_hits=(center>0).sum(),near_hits=near.sum()))
                print(key,len(x),int((center>0).sum()),flush=True)
    table=pd.concat([anchor,*results],axis=1)
    assert table.columns.is_unique
    table.to_parquet(LARGE/"public_calls.parquet",index=False,compression="zstd")
    write(pd.DataFrame(summary),OUTD/"public_calls_sources.tsv")
    print("aligned",len(table))

if __name__=="__main__":
    collect()
