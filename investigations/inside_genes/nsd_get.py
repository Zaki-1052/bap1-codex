# investigations/inside_genes/nsd_get.py
"""Download and verify one size-checked merged BigWig at a time."""
from nsd_inventory import *
import subprocess,shutil,pyBigWig,json
from argparse import ArgumentParser
from concurrent.futures import ThreadPoolExecutor
TEMP=W/'scratch/inside_genes'


def retrieve(row,folder):
    f=folder/row.file
    assert f.name==row.file and row.url.endswith('/'+row.file)
    assert row.url.startswith('https://ftp.ncbi.nlm.nih.gov/')
    stamp=f.with_suffix('.json')
    if stamp.exists() and f.exists():
        prev=json.loads(stamp.read_text())
        assert prev['sha256']==hash_file(f) and prev['url']==row.url and prev['bytes']==row.size
        return prev
    part=f.with_suffix('.partial')
    if shutil.disk_usage(folder).free-row.size<60*2**30:raise RuntimeError('check reserve before downloading')
    cmd=['curl','--fail','--silent','--show-error','--location','--retry','5','--retry-connrefused',
         '--continue-at','-','--connect-timeout','30','--max-time','3600','--output',part,row.url]
    print(list(map(str,cmd)),flush=True)
    subprocess.run(cmd,check=True)
    assert part.stat().st_size==row.size
    with pyBigWig.open(str(part)) as h:
        assert h.isBigWig()
        chroms=h.chroms()
        print(row.file,list(chroms.items())[:4],h.header(),flush=True)
        stages=list(chroms)
        key='chr1' if 'chr1' in stages else '1'
        assert chroms[key]==197195432,('expected mm9 chr1',key,chroms[key])
        t=h.intervals(key,3000000,3300000)
        assert len(t)>0
        print(len(t),'examples',t[:4],flush=True)
    part.replace(f)
    doc=dict(file=row.file,bytes=row.size,url=row.url,modified=row.modified,sha256=hash_file(f),chroms=len(chroms),
             chr1=chroms[key],prefix=key)
    stamp.write_text(json.dumps(doc,indent=2)+'\n')
    return doc


if __name__=='__main__':

    parser=ArgumentParser()
    parser.add_argument('which',choices=['CG'])
    choice=parser.parse_args().which
    t=read(TAB/'nsd_sizes.tsv').query("series=='GSE212845'")
    assert len(t)==2
    with ThreadPoolExecutor(2) as pool:
        stats=list(pool.map(lambda row:retrieve(row,DOWN),t.itertuples()))
    write(pd.DataFrame(stats),TAB/'nsd_cg_download.tsv')
