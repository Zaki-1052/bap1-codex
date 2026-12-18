# investigations/composition/code/get_cells.py
"""Select public adult methylome references, fetch, validate and retain compact CG and CAC observations."""
from atlas_metadata import *
import subprocess
import argparse
from concurrent.futures import ThreadPoolExecutor
import os, sys, shutil
import hashlib
import pyarrow as pa
import pyarrow.parquet as pq
import gzip
import json
import pysam

SAMPLE={"CB Granule Glut":96,"CBX Purkinje Gaba":40,"CBX Golgi Gly-Gaba":40,"CBX MLI Megf11 Gaba":40,
        "Bergmann NN":40,"Oligo NN":40,"CB PLI Gly-Gaba":24,"CBX MLI Cdh22 Gaba":24,"VLMC NN":20,
        "OPC NN":10,"Astro-NT NN":10,"Endo NN":7}
NAMES=["Granule","Purkinje","Golgi","MLI","Bergmann","Oligo","PLI","MLI_Cdh22","VLMC","OPC","Astro","Endo"]
RNG=614103
DT=np.dtype([("pos","<u4"),("ch","u1"),("ctx","u1"),("met","<u2"),("cov","<u2")])
def select_cells():
    x=read(TAB/"CB_cells.tsv.gz")
    assert x.cell.is_unique and x.PassBasicQC.all() and x.Technology.eq("snmC-seq3").all()
    # Split *source samples*, not random cytosines. Multiple dissections can share animals.
    # Alternate collection batches within each dissection, then sample across plates within each half.
    ss=x[["Sample","CEMBARegion"]].drop_duplicates().sort_values(["CEMBARegion","Sample"])
    ss["half"]=ss.groupby("CEMBARegion").cumcount()%2
    x=x.merge(ss,on=["Sample","CEMBARegion"],validate="many_to_one")
    rng=np.random.default_rng(RNG)
    x=x.assign(rnd=rng.random(len(x))).sort_values("rnd")
    rows=[]
    for (label,n),name in zip(SAMPLE.items(),NAMES):
        z=x[x.Subclass==label].copy()
        z["sample_index"]=z.groupby("Sample").cumcount()
        z=z.sort_values(["sample_index","rnd"])
        z["split_index"]=z.groupby("half").cumcount()
        z=z.sort_values(["split_index","rnd"]).head(n)
        assert len(z)==n
        rows.append(z.assign(category=name,within_type=np.arange(len(z))))
    z=pd.concat(rows,ignore_index=True).sort_values(["within_type","category"])
    assert z.url.str.startswith("https://ftp.ncbi.nlm.nih.gov/geo/samples/").all()
    assert z.acc.is_unique and z.cell.is_unique
    return z

def transfer(r):
    f=SCRATCH/(r.acc+".tsv.gz")
    dest=LARGE/(r.acc+".parquet")
    log=LARGE/(r.acc+".json")
    if log.exists():
        a=json.loads(log.read_text())
        assert dest.is_file() and a['cell']==r.cell and hash_file(dest)==a["product_sha"]
        return a
    if shutil.disk_usage(SCRATCH).free<65*1024**3:raise RuntimeError("Temporary storage pressure")
    if not f.is_file():
        part=SCRATCH/(r.acc+".part")
        subprocess.run(["curl","--fail","--location","--silent","--show-error","--retry","4","--speed-limit","1000",
                    "--speed-time","90","--connect-timeout","15","--continue-at","-","--output",str(part),r.url],check=True)
        part.rename(f)
    temp=SCRATCH/(r.acc+".bin")
    result=subprocess.run([str(LARGE/"parse_allc"),str(f),str(temp)],capture_output=True)
    if result.returncode:
        raise ValueError((r.cell,result.returncode,result.stderr[:350]))
    counts=dict(zip(["rows","autosomal","cg","mcg","cov_cg","cac","mcac","cov_cac"], map(int,result.stdout.split())))
    assert len(counts)==8 and temp.stat().st_size==DT.itemsize*(counts["cg"]+counts["cac"])
    raw=np.fromfile(temp,DT)
    assert raw["met"].sum()==counts["mcg"]+counts["mcac"] and raw["cov"].sum()==counts["cov_cg"]+counts["cov_cac"]
    assert np.all((raw["ch"]>0)&(raw["ch"]<=19)) and raw["ctx"].max()<=3
    assert np.all(raw["met"]<=raw["cov"])
    rate=counts["mcg"]/counts["cov_cg"]
    assert abs(rate-r.mCGFrac)<0.03,(r.cell,rate,r.mCGFrac)
    # Check chromosome order and site membership using a disjoint implementation and the mm10 reference.
    ref=pysam.FastaFile(str(FA))
    mask=(raw["ch"]==1)
    seq=ref.fetch("chr1")
    z=raw[mask][::301]
    def check(v):
        k=int(v["ctx"]);p=int(v["pos"])
        return (seq[p:p+2],seq[p:p+3],seq[p-1:p+1],seq[p-2:p+1])[k]==("CG","CAC","CG","GTG")[k]
    match=np.mean([check(v) for v in z])
    ref.close()
    if match<.997:raise RuntimeError((r.cell,'coordinate mismatch',match))
    tab=pa.table({k:raw[k] for k in DT.names})
    pq.write_table(tab,dest,compression="zstd",use_dictionary=["ch","ctx","met","cov"])
    info=dict(cell=r.cell,acc=r.acc,category=r.category,half=r.half,source_bytes=f.stat().st_size,
              source_sha=hash_file(f),product_sha=hash_file(dest),ref_concordance=match,
              observed_cg=rate,metadata_cg=r.mCGFrac,observed_cac=counts["mcac"]/counts["cov_cac"],**counts)
    log.write_text(json.dumps(info,indent=2))
    print(r.acc,r.cell,r.category,counts["rows"],round(rate,5),round(r.mCGFrac,5),match,flush=True)
    # Raw transfer is an unmodified public download. Retain URL, checksum and compact sites.
    if not r.within_type==0:
        temp.unlink()
        f.unlink()
    return info

def main():
    ap=argparse.ArgumentParser()
    ap.add_argument("--limit",type=int,default=0)
    ap.add_argument("--workers",type=int,default=2)
    args=ap.parse_args()
    assert sys.byteorder=="little"
    z=select_cells()
    print(pd.crosstab(z.category,z.half),flush=True)
    write(z,TAB/"reference_manifest.tsv")
    if args.limit:z=z.iloc[:args.limit]
    with ThreadPoolExecutor(args.workers) as pool:
        rows=list(pool.map(transfer,z.itertuples()))
    write(pd.DataFrame(rows), TAB/(f"reference_first_{args.limit}.tsv" if args.limit else "reference_provenance.tsv"))

if __name__=="__main__":main()
