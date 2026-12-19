# investigations/polycomb/code/matlik.py
"""Independent normal H3K27me3 trajectories from published cerebellar GC ChIP-seq."""
from anchors import *
import pyBigWig, subprocess, re, json, shutil, argparse
import requests
from datetime import datetime,timezone

BASE=RET/'matlik'
META=RET/'ramesh/GSE223485_gsm.txt'
BASE.mkdir(exist_ok=True)

def manifest():
    out=[]
    for entry in META.read_text().split("^SAMPLE = ")[1:]:
        meta=entry.splitlines()
        gsm=meta[0]
        title=next(v.split(" = ",1)[1] for v in meta if v.startswith('!Sample_title ='))
        if 'H3K27me3' not in title:continue
        assert "Assembly: mm10" in entry and "cerebellum" in entry
        uri=next(v.split(' = ',1)[1] for v in meta if v.startswith('!Sample_supplementary_file_2 ='))
        assert uri.startswith("ftp://ftp.ncbi.nlm.nih.gov/geo/samples/") and uri.endswith('.bw') and gsm in uri
        url=uri.replace("ftp://","https://")
        age=title.split(',')[0]
        assert re.search(r'P(7|12|21)',age)
        reps=','.join(re.findall(r'rep(\d+)',title))
        assert reps and f'_{age}_' in url
        role='input' if 'Input' in title else 'IP'
        assert (role=='input')==('_input_' in url)
        out.append(dict(gsm=gsm,title=title,age=age,role=role,reps=reps,url=url))
    d=pd.DataFrame(out)
    assert len(d)==25 and d.gsm.is_unique
    assert d.loc[d.role.eq('IP')].groupby('age').size().to_dict()=={'P7':5,'P12':4,'P21':5}
    write(d,TAB/'matlik_manifest.tsv')
    return d

def get(r):
    x=SCRATCH/(r.gsm+".bw")
    h=requests.head(r.url,allow_redirects=True,timeout=20)
    h.raise_for_status()
    expected=int(h.headers['Content-Length'])
    assert expected>1000000
    if not x.exists() or x.stat().st_size!=expected:
        if shutil.disk_usage(SCRATCH).free<68*1024**3:raise RuntimeError('disk space')
        cmd=['curl','--fail','--silent','--show-error','--location','--connect-timeout','25','--retry','4',
             '--continue-at','-','--output',str(x),r.url]
        print(*cmd,flush=True)
        subprocess.run(cmd,check=True)
    assert x.stat().st_size==expected
    return x

def inspect(r):
    p=get(r)
    with pyBigWig.open(str(p)) as f:
        print(p,f.header(),f.chroms('chr1'),flush=True)
        for chrom,lo,hi in [('chr1',0,50000),('chr1',3400000,3600000),('chr5',35000000,35100000)]:
            z=f.intervals(chrom,lo,hi)
            if z is None:
                print('no intervals',chrom,lo,hi)
                continue
            a=np.array(z)
            print(chrom,lo,hi,len(z),z[:5],np.quantile(a[:,1]-a[:,0],[0,.25,.5,.75,1]),np.quantile(a[:,2],[0,.25,.5,.75,1]),flush=True)

if __name__=='__main__':
    d=manifest()
    for r in d.iloc[[0,5,9,14]].itertuples():inspect(r)
