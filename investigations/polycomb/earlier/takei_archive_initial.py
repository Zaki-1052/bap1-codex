# investigations/polycomb/code/takei_archive.py
"""Retrieve openly deposited tissue spot tables from Takei et al. via their Zenodo record links."""
from pathlib import Path
import argparse
import hashlib
import json
import os
import shlex
import shutil
import subprocess
from datetime import datetime, timezone

BASE='https://zenodo.org/records/7693825/files/'
STORE=Path(os.environ['PCWORK'])/'takei'
TEMP=Path(os.environ['TMPDIR'])/'takei'
OUTPUT=Path(os.environ['PC'])/'results'
TEMP.mkdir(exist_ok=True)

# Data links and MD5s from https://zenodo.org/records/7693825.
# Byte sizes from the direct per-file header requests in logs/takei_data_check.log.
SOURCES={'rep1':('cerebellum_rep1.tar.gz','758ebb152de837493a9c4d84471d62b4',2846258062),
         'rep2':('cerebellum_rep2.tar.gz','411edf7e4ebcfaf6e6619c5c8d30c415',5280540324),
         'mean':('cerebellum-mean-IF-intensity-4015cells.csv','e85349e1df902f6a785bca1f031f3b76',526850),
         'rna':('transcriptomic-data.zip','c29594d9ed0f4dfea67c0140c56050a1',462448183),
         'readme':('readme.txt','2909e381aa90291e67c95752a9c65a43',None)}


def file_for(name):
    return (STORE if name in ['mean','readme'] else TEMP)/SOURCES[name][0]


def note(name):
    return OUTPUT/f'takei_{name}.json'


def verified(name):
    path=file_for(name)
    metadata=json.loads(note(name).read_text())
    assert path.stat().st_size==metadata['bytes'] and path.stat().st_mtime_ns==metadata['mtime_ns']
    assert metadata['md5']==SOURCES[name][1]
    return path


def fetch(name):
    path=file_for(name)
    file,md5,size=SOURCES[name]
    url=BASE+file+'?download=1'
    if not path.exists() or (size and path.stat().st_size<size):
        if shutil.disk_usage(path.parent).free<65*1024**3+(size or 4096):
            raise RuntimeError('protect workspace during archive retrieval')
        command=['curl','--fail','--show-error','--silent','--location','--connect-timeout','30',
                 '--max-time','1800','--retry','2','--continue-at','-','--output',str(path),url]
        print(datetime.now(timezone.utc).isoformat(),shlex.join(command),flush=True)
        subprocess.run(command,check=True)
    assert size is None or path.stat().st_size==size
    m=hashlib.md5()
    sha=hashlib.sha256()
    with path.open('rb') as handle:
        while chunk:=handle.read(2**20):
            m.update(chunk)
            sha.update(chunk)
    assert m.hexdigest()==md5,(name,m.hexdigest(),md5)
    meta=dict(file=file,url=url,bytes=path.stat().st_size,expected_md5=md5,
              sha256=sha.hexdigest(),md5=m.hexdigest(),mtime_ns=path.stat().st_mtime_ns)
    print(meta,flush=True)
    note(name).write_text(json.dumps(meta,indent=2))
    assert verified(name)==path


if __name__=='__main__':
    cli=argparse.ArgumentParser()
    cli.add_argument('name',choices=list(SOURCES))
    fetch(cli.parse_args().name)
