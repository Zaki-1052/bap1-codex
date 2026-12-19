# investigations/polycomb/code/conway_peaks.py
"""Recover independent feature lists and per-IP peak support from GSE162739."""
from conway_manifest import *
import subprocess,gzip,time,argparse
PEAKS=SRC/'peaks'
PEAKS.mkdir(exist_ok=True)
def inventory(pilot):
    rows=[]
    x=read(ROSTER)
    for entry in x.itertuples():
        if not entry.mark in MARKS:continue
        if pilot and entry.gsm not in ['GSM4958808','GSM4958814','GSM5315896','GSM5315885']:continue
        assert entry.file.startswith('ftp://ftp.ncbi.nlm.nih.gov/geo/samples/') and entry.file.endswith('.bed.gz')
        url=entry.file.replace('ftp://','https://')
        path=PEAKS/(entry.gsm+'.bed.gz')
        if not path.exists():
            part=path.with_suffix('.transient')
            cmd=['curl','--fail','--silent','--show-error','--location','--retry','4','--connect-timeout','25','--max-time','240',
                 '--output',part,url]
            print(*cmd,flush=True)
            subprocess.run(cmd,check=True)
            time.sleep(.45)
            with gzip.open(part,'rb') as f:
                while f.read(2**20):pass
            part.replace(path)
        with gzip.open(path,'rt') as f:
            lines=[]
            for i,s in enumerate(f):
                if i<3:lines.append(s.rstrip())
        print(entry.gsm,entry.title,'rows',i+1,lines if pilot else '',flush=True)
        rows.append(dict(gsm=entry.gsm,title=entry.title,url=url,file=path,bytes=path.stat().st_size,sha256=hash_file(path),n=i+1))
    if not pilot:
        assert len(rows)==x['mark'].isin(MARKS).sum()
        write(pd.DataFrame(rows),TAB/'conway_peak_sources.tsv')
if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('--pilot',action='store_true')
    inventory(ap.parse_args().pilot)
