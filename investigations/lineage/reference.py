# investigations/lineage/reference.py
"""Public cell-resolved maps of regulatory elements in developing mouse cerebellum."""
from common import *
import re,requests,subprocess,shutil

ROOT=Path(__file__).resolve().parent
OUTL=ROOT/"results"
WD=W/"downloads/lineage"
LV=W/"retained/lineage"
for f in (WD,LV,OUTL):f.mkdir(exist_ok=True,parents=True)
BASE="https://apps.kaessmannlab.org/mouse_cereb_atac/"

def main():
    r=requests.get(BASE,timeout=(10,45));r.raise_for_status()
    (WD/'data_page.html').write_bytes(r.content)
    rows=[]
    for name in ["Mouse_Cereb_ATAC_Cell_info.txt","Mouse_Cereb_ATAC_CRE_info.txt","Mouse_Cereb_ATAC_CREs_SE.rds"]:
        assert f'href="{name}"' in r.text
        file=WD/name
        if not file.exists():
            if shutil.disk_usage(WD).free<70*1024**3:raise RuntimeError("disk space")
            target=file.with_suffix(file.suffix+".partial")
            subprocess.run(["curl","--fail","--location","--silent","--show-error","--retry","4",
                     "--connect-timeout","20","--speed-limit","5000","--speed-time","120",
                     "--continue-at","-","--output",str(target),BASE+name],check=True)
            assert target.stat().st_size>1e6
            if name.endswith("txt"):
                with target.open() as f:
                    line=f.readline()
                    assert not line.strip().startswith('<')
                    print(line[:600],f.readline()[:550],flush=True)
            target.replace(file)
        row=dict(file=name,source=BASE+name,size=file.stat().st_size,sha256=hash_file(file))
        print(row,flush=True)
        rows.append(row)
    write(pd.DataFrame(rows),OUTL/"reference_sources.tsv")

if __name__=="__main__":main()
