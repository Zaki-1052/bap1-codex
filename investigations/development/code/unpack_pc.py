# investigations/development/code/unpack_pc.py
"""Materialize regular processed tracks for GSE166423 within retained storage."""
from list_geo import *
from public_peaks import OUTD,LARGE
import tarfile
import shutil
import pyBigWig

DEST=LARGE/"purkinje"

def extract():
    DEST.mkdir(exist_ok=True,parents=True)
    rows=[]
    for key in ["ATAC-seq_broadPeaks","OxBS-Seq_BS-Seq_bigWigs"]:
        listing=read(OUTD/f"GSE166423_{key}_inventory.tsv")
        with tarfile.open(GEO/f"GSE166423_{key}.tar.gz","r|gz") as f:
            for item in f:
                if not item.isfile():continue
                assert item.name in listing.member.values and Path(item.name).name==item.name
                dest=DEST/item.name
                with open(dest,"wb") as out:
                    shutil.copyfileobj(f.extractfile(item),out,length=1024*1024)
                assert item.size==dest.stat().st_size
                row=dict(file=item.name,bytes=item.size,sha256=hash_file(dest))
                print(item.name,item.size,flush=True)
                if dest.suffix==".bw":
                    with pyBigWig.open(str(dest)) as bw:
                        print(list(bw.chroms().items())[:3],bw.header(),flush=True)
                        chrom=next(iter(bw.chroms()))
                        a=bw.intervals(chrom,3000000,10000000)
                        print(a[:4],flush=True)
                        d=np.asarray(a)
                        print(np.quantile(d[:,2],[0,.25,.5,.95,1]),"width",np.unique(d[:,1]-d[:,0])[:10],flush=True)
                        row.update(bw.header())
                else:
                    print(dest.read_text()[:180],flush=True)
                rows.append(row)
    write(pd.DataFrame(rows),OUTD/"purkinje_files.tsv")

if __name__=="__main__":
    extract()
