# investigations/polycomb/code/cage.py
"""Resolve independent cerebellar CAGE starts near Zic1/4 directly in mm10."""
from common import *
import gzip,re,json,shutil,requests
from urllib.parse import urljoin

ROOT=Path(os.environ["PCWORK"])/"cage"
ROOT.mkdir(exist_ok=True)
TAB=Path(os.environ["PC"])/"results"
URL='https://epd.expasy.org/mga/mm10/fantom5/fantom5.html'
CHR=b'NC_000075.6'  # GRCm38 chr9
def save_file(url,name):
    path=ROOT/name
    with requests.get(url,stream=True,timeout=(15,180)) as res:
        res.raise_for_status()
        size=int(res.headers['Content-Length']) if 'Content-Length' in res.headers else None
        temp=path.with_suffix('.partial')
        with temp.open('wb') as out:
            for b in res.iter_content(2**20):out.write(b)
        if size: assert temp.stat().st_size==size
    temp.replace(path)

def resolve():
    index=ROOT/'fantom5.html'
    if not index.exists():save_file(URL,index.name)
    links=[urljoin(URL,l) for l in re.findall("href='([^']+)'",index.read_text()) if re.search('cerebellum_cNeonateN(06|09|30)',l)]
    print('age-specific files',len(links))
    assert len(set(links))==len(links)==7
    rows=[]
    for url in links:
        assert shutil.disk_usage(ROOT).free>68*1024**3
        name=url.rsplit('/',1)[-1]
        tag=re.search(r'CNhs\d+',name)[0]
        age=int(re.search(r'NeonateN(\d+)',name)[1])
        m=ROOT/(tag+'.json')
        path=ROOT/name
        bed=ROOT/(tag+'.tsv.gz')
        print(tag,age,url)
        if m.exists():
            info=json.loads(m.read_text())
            assert info['url']==url and info['sha256']==hash_file(path) and info['locus_hash']==hash_file(bed)
        else:
            if not path.exists():save_file(url,name)
            total,n=0,0
            region=[]
            # SGA uses 1-based genomic positions. Count all tags (last field).
            with gzip.open(path,'rb') as f:
                for line in f:
                    c,feature,pos,strand,count=line.rstrip().split(b'\t')
                    assert feature==b'CAGE' and strand in (b'+',b'-') and count.isdigit()
                    count=int(count)
                    total+=count
                    if c==CHR:
                        n+=count
                        ix=int(pos)-1
                        if 90200000<=ix<92100000:
                            region.append([ix,strand.decode(),count])
            assert (total>n>=len(region)>0)
            d=pd.DataFrame(region,columns=['start','strand','reads'])
            assert d.reads.min()>0
            write(d,bed,compression={'method':'gzip','mtime':0})
            info=dict(Tag=tag,age=age,url=url,bytes=path.stat().st_size,sha256=hash_file(path),total=total,chr9=n,n_local=d.reads.sum().item(),locus_hash=hash_file(bed))
            print(tag,total,n,len(region),info['n_local'])
            m.write_text(json.dumps(info,indent=2))
        rows.append(info)
    src=pd.DataFrame(rows)
    write(src,TAB/'cage_sources.tsv')
    return src

def count(src):
    tss=read(TAB/'zic_region_genes.tsv')
    tss=tss[tss.name.isin(['Zic1','Zic4','Gm29478','Gm28703','Gm28652','Gm31409','A730094K22Rik'])]
    assert len(tss)==7
    rows=[]
    for r in src.itertuples(index=False):
        d=read(ROOT/(r.Tag+'.tsv.gz'))
        assert d.reads.sum()==r.n_local
        for p in tss.itertuples(index=False):
            for dist in (100,500,2000):
                q=d[d.start.between(p.tss-dist,p.tss+dist)]
                plus=q[q.strand==p.strand]
                n=plus.reads.sum()
                m=q.reads.sum()-n
                if n:
                    peak=plus.groupby('start').reads.sum()
                    high=peak.idxmax()
                    value=peak.max()
                else:high,value=np.nan,0
                rows.append([r.Tag,r.age,p.name,p.tss,dist,p.strand,n,m,n/r.total*1e6,m/r.total*1e6,high,value])
    out=pd.DataFrame(rows,columns=['tag','days','gene','tss','radius','strand','sense','other','sense_tpm','other_tpm','peak','n_peak'])
    write(out,TAB/'zic_cage.tsv')
    print(out.query('radius==500').groupby(['gene','days'])[['sense','other','sense_tpm','other_tpm']].mean().round(2))
if __name__=='__main__':count(resolve())
