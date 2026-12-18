# investigations/acquisition/external_source.py
"""Inventory and retrieve direct (never imputed) TAB and WGBS references from GEO."""
from tiles import *
import gzip,re,subprocess,shutil,certifi

DIR=W/'downloads/acquisition'
SERIES='GSE140125'
METADATA=f'https://ftp.ncbi.nlm.nih.gov/geo/series/GSE140nnn/{SERIES}/soft/{SERIES}_family.soft.gz'


def retrieve(path,url):
    assert url.startswith('https://ftp.ncbi.nlm.nih.gov/geo/')
    if path.is_file():return path
    free=shutil.disk_usage(W).free/2**30
    if free<54:raise RuntimeError(('check storage',free))
    pending=path.with_suffix('.pending')
    cmd=['curl','-fsSL','--cacert',certifi.where(),'--connect-timeout','25','--max-time','1200',
         '--retry','5','--retry-connrefused','--continue-at','-','--output',str(pending),url]
    print('free GiB',round(free,1),'fetch',cmd,flush=True)
    subprocess.run(cmd,check=True)
    subprocess.run(['gzip','--test',str(pending)],check=True)
    pending.replace(path)
    return path


def inventory():
    DIR.mkdir(exist_ok=True,parents=True)
    meta=retrieve(DIR/(SERIES+'.soft.gz'),METADATA)
    print('source',METADATA,hash_file(meta),flush=True)
    text=gzip.decompress(meta.read_bytes()).decode()
    assert '^SERIES = GSE140125' in text
    out=[]
    for z in text.split('^SAMPLE = ')[1:]:
        code=z.splitlines()[0]
        title=next(k.split(' = ',1)[1] for k in z.splitlines() if k.startswith('!Sample_title = '))
        m=re.fullmatch(r'(7|79)w_cerebellum_rep([12])_(wgbs|techRep([12])_tabSeq)',title)
        if not m:continue
        age,rep,assay,technical=m.groups()
        assert all(k in z for k in ['age: '+age+' week','tissue: cerebellum','strain: C57BL/6J',
                                    'gender: male','Genome_build: mm9'])
        url,=[k.split(' = ',1)[1].replace('ftp://','https://') for k in z.splitlines()
              if k.startswith('!Sample_supplementary_file_')]
        assert f'/{code}/suppl/{code}_' in url and url.endswith('.bismark.cov.gz')
        out.append(dict(gsm=code,title=title,week=int(age),rep=int(rep),assay='WGBS' if assay=='wgbs' else 'TAB',
                 technical=0 if technical is None else int(technical),url=url,file=url.split('/')[-1],assembly='mm9'))
    t=pd.DataFrame(out)
    assert t.gsm.is_unique and len(t)==12 and not t.duplicated(['week','rep','assay','technical']).any()
    assert np.all(t.groupby(['week','rep','assay']).size().unstack()[['TAB','WGBS']].values==[2,1])
    return t


def collect():
    t=inventory()
    hashes=[]
    write(t,TAB/'TAB_sources.tsv')
    for r in t.itertuples():
        p=retrieve(DIR/r.file,r.url)
        with gzip.open(p,'rt') as h:
            first=h.readline().rstrip()
            second=h.readline().rstrip()
        print('verified',p.name,p.stat().st_size,first,second,flush=True)
        hashes.append(dict(bytes=p.stat().st_size,sha256=hash_file(p)))
    write(pd.concat([t,pd.DataFrame(hashes)],axis=1),TAB/'TAB_files.tsv')


if __name__=='__main__':collect()
