# investigations/acquisition/annotations_source.py
"""Obtain official mm10 annotations without disclosing any local coordinates."""
from tiles import *
from datetime import datetime,timezone
import subprocess,gzip,certifi
import pyBigWig
from concurrent.futures import ThreadPoolExecutor

DOWN=W/'downloads/acquisition'
HOST='https://hgdownload.soe.ucsc.edu/'
TABLES=['ncbiRefSeq','cpgIslandExt','cpgIslandExtUnmasked','rmsk']
ITEMS=['goldenPath/mm10/database/'+name+suffix for name in TABLES for suffix in ('.sql','.txt.gz')]
ITEMS+=['gbdb/mm10/fantom5/mm10.cage_peak.bb']


def get(key):
    path=DOWN/Path(key).name
    url=HOST+key
    if not path.is_file():
        partial=path.with_suffix(path.suffix+'.part')
        cmd=['curl','--cacert',certifi.where(),'--silent','--show-error','--fail','--location','--connect-timeout','20','--retry','4',
             '--retry-connrefused','--max-time','1200','--output',str(partial),url]
        print(cmd,flush=True)
        subprocess.run(cmd,check=True)
        partial.replace(path)
    assert path.stat().st_size>100
    if key.endswith('.gz'):
        with gzip.open(path,'rt') as f:
            first=f.readline().rstrip()
            count=1+sum(1 for line in f)
        assert count>10000 and first.startswith(tuple('0123456789'))
        print(path.name,'rows',count,'sample',first[:330],flush=True)
    elif key.endswith('.bb'):
        with pyBigWig.open(str(path)) as handle:
            assert handle.isBigBed()
            assert all(handle.chroms(c)==LENGTHS[c] for c in AUTO)
            print(path.name,'header',handle.header(),'SQL',handle.SQL(),flush=True)
            first=handle.entries('chr19',0,LENGTHS['chr19'])[0]
            print('first',str(first)[:750],flush=True)
        count=None
    else:
        assert 'CREATE TABLE' in path.read_text()
        count=None
    return dict(url=url,file=path.name,sha256=hash_file(path),bytes=path.stat().st_size,rows=count,
                modified=datetime.fromtimestamp(path.stat().st_mtime,tz=timezone.utc).isoformat())


if __name__=='__main__':
    DOWN.mkdir(exist_ok=True)
    with ThreadPoolExecutor(3) as pool:
        entries=list(pool.map(get,ITEMS))
    write(pd.DataFrame(entries),TAB/'annotations.tsv')
