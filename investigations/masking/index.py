# investigations/masking/index.py
"""Obtain the UCSC mm10 index distributed by Bowtie2, not the GRC build or a masked copy."""
import hashlib,json,zipfile,subprocess,shutil,requests,os
from pathlib import Path
from common import *

INDEX='https://genome-idx.s3.amazonaws.com/bt/mm10.zip'
SIZE=3369732131
PARTS=['mm10.'+s+'.bt2' for s in ['1','2','3','4','rev.1','rev.2']]
HERE=Path(__file__).resolve().parent
DIR=W/'reference_data/mm10_full'
SCR=W/'scratch/masking'
TAB=HERE/'results'
ARC=SCR/'mm10.zip'


def get():
    assert shutil.disk_usage(W).free>55*1024**3
    resp=requests.head(INDEX,timeout=(20,60))
    resp.raise_for_status()
    assert int(resp.headers['Content-Length'])==SIZE
    if not ARC.exists() or ARC.stat().st_size<SIZE:
        cmd=['curl','-fsSL','--retry','4','--retry-connrefused','--connect-timeout','30',
             '--max-time','3600','--continue-at','-','--output',str(ARC),INDEX]
        print(cmd,flush=True)
        subprocess.run(cmd,check=True)
    assert ARC.stat().st_size==SIZE
    sha=hash_file(ARC)
    print('archive',sha,flush=True)
    rows=[]
    with zipfile.ZipFile(ARC) as z:
        assert set(z.namelist())==set(PARTS+['mm10.dict','mm10.manifest.json'])
        for name in PARTS+['mm10.dict','mm10.manifest.json']:
            temp=SCR/(name+'.part')
            dest=DIR/name
            with z.open(name) as h,temp.open('wb') as f:
                shutil.copyfileobj(h,f,length=4*1024*1024)
            assert temp.stat().st_size==z.getinfo(name).file_size
            row=dict(name=name,bytes=temp.stat().st_size,sha256=hash_file(temp),crc32=f'{z.getinfo(name).CRC:08x}',
                     archive=INDEX,archive_sha=sha,archive_bytes=SIZE,modified=resp.headers['Last-Modified'])
            if dest.exists():assert hash_file(dest)==row['sha256']
            temp.replace(dest)
            rows.append(row)
            print(name,row['bytes'],row['sha256'],flush=True)
    write(pd.DataFrame(rows),TAB/'index_files.tsv')
    meta=json.loads((DIR/'mm10.manifest.json').read_text())
    print(meta)
    shutil.copyfile(DIR/'mm10.manifest.json',TAB/'bowtie_manifest.json')


if __name__=='__main__':get()
