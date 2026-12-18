# investigations/development/code/get_geo.py
"""Fetch selected public GEO supplements and inventory regular files. Never execute or extract arbitrary paths."""
import shutil
from pathlib import Path
import subprocess
import tarfile
from list_geo import *

def fetch(gse):
    assert gse in ("GSE60731","GSE212441","GSE166423"),gse
    for url in read(HERE/"results"/f"{gse}_files.tsv").url:
        assert url.startswith(f"https://ftp.ncbi.nlm.nih.gov/geo/series/{gse[:-3]}nnn/{gse}/suppl/{gse}_")
        name=url.rsplit("/",1)[1]
        if name.endswith("_ChIP-seq_broadPeaks.tar.gz"):
            continue
        print("request",url,flush=True)
        out=GEO/name
        if not out.exists():
            target=out.with_suffix(out.suffix+".part")
            subprocess.run(["curl","--fail","--location","--silent","--show-error","--retry","5","--connect-timeout","20",
                            "--speed-limit","2000","--speed-time","80","--continue-at","-","--output",str(target),url],check=True)
            target.rename(out)
        rows=[]
        print("archive",out.stat().st_size,hash_file(out),flush=True)
        with tarfile.open(out,"r:*") as a:
            for member in a:
                if member.isfile():
                    rows.append(dict(archive=name,member=member.name,size=member.size))
        assert len(rows)
        write(pd.DataFrame(rows),HERE/"results"/(name.split(".tar")[0]+"_inventory.tsv"))
        print("members",len(rows),flush=True)

if __name__=="__main__":
    with ThreadPoolExecutor(2) as pool:
        list(pool.map(fetch,sys.argv[1:]))
