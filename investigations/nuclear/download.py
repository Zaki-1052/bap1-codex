# investigations/nuclear/download.py
"""Fetch specific public mouse comparison data from the series inventory. No unstated replacements."""
from sources import *
import argparse,shutil,tarfile,pyBigWig
from concurrent.futures import ThreadPoolExecutor

def acquire(row):
    file=PUB/row.name
    assert row.source.startswith(FTP+"/") and row.source.endswith('/'+row.name)
    if not file.exists():
        temp=PUB/(row.name+".part")
        if shutil.disk_usage(PUB).free<78*1024**3:raise RuntimeError("storage reserve")
        subprocess.run(["curl","--fail","--location","--silent","--show-error","--retry","4",
                    "--connect-timeout","20","--speed-limit","4000","--speed-time","150",
                    "--continue-at","-","--output",str(temp),row.source],check=True)
        temp.rename(file)
    out=dict(file=row.name,uri=row.source,size=file.stat().st_size,sha256=hash_file(file))
    if row.name.endswith('.bigwig'):
        with pyBigWig.open(str(file)) as b:
            assert b.isBigWig() and all(b.chroms(c)==LENGTHS[c] for c in AUTO)
            out.update(b.header())
            assert out['nBasesCovered']>0
    elif row.name.endswith('.tar.gz'):
        with tarfile.open(file,'r|gz') as f:
            names=[e.name for e in f if e.isfile()]
            out["members"]=len(names)
            print("members",names[:2])
    else:raise ValueError(row.name)
    print(out,flush=True)
    return out

if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("--task",required=True,choices=["dip","marks"])
    args=p.parse_args()
    t=read(TAB/"series_sources.tsv")
    if args.task=="dip":s=t[t.name.eq("GSE246785_mouse.cpg_b1m.color2.tar.gz")]
    if args.task=="marks":s=t[t.key.eq("GSE339012")&~t.name.str.contains("e123")]
    print(s.name.to_list(),flush=True)
    assert len(s)==(1 if args.task=="dip" else 6)
    with ThreadPoolExecutor(2) as pool:records=list(pool.map(acquire,s.itertuples()))
    write(pd.DataFrame(records),TAB/f"external_{args.task}.tsv")
