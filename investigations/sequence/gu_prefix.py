# investigations/sequence/gu_prefix.py
"""Download fixed-length public ENA FASTQ prefixes to assess controls, not to re-call a methylome."""
from common import *
import requests,zlib,re,argparse,shutil,time,json
from concurrent.futures import ThreadPoolExecutor
from sources import TAB,KEEP,SRC
import openpyxl

CACHE=W/'scratch/sequence/gu'
PREFIX=170_000_000
STEP=32_000_000


def roster():
    t=read(TAB/'gu_ena.tsv')
    x=read(TAB/'gu_sequencing.tsv')
    f=SRC/'gu'/read(TAB/'gu_control_file.tsv').file.item()
    assert hash_file(f)==read(TAB/'gu_control_file.tsv').sha256.item()
    ws=openpyxl.load_workbook(f,data_only=True,read_only=True)['Supplementary Table 2']
    rows=list(ws.iter_rows(min_row=5,max_row=20,values_only=True))
    assert len(rows)==len(x)==16 and x.spots.is_unique
    assert rows[0][1]=='Cortex' and rows[8][1]=='Neuronal nuclei'
    for i,row in enumerate(rows):
        assert row[3]==x.spots.iloc[i]
        assert row[2].endswith('0'+str(x.rep.iloc[i]))
        assert row[2].split('_')[0]=={'WT':'WT','3a1KO':'Dnmt3a1 KO','3a2KO':'Dnmt3a2 KO',
                                      '3a1dN':'Dnmt3a1DN KO'}[x.genotype.iloc[i]]
    x=x.assign(reported=[r[4] for r in rows])
    out=t.merge(x[['gsm','run','reported']],on=['gsm','run'],validate='m:1')
    assert len(out)==32
    return out


def get(r):
    assert r.url.startswith('https://ftp.sra.ebi.ac.uk/')
    name=f'{r.run}_{r.mate}'
    path=CACHE/f'{name}.prefix'
    info=KEEP/'gu'/f'{name}_prefix.json'
    if info.exists():
        metadata=json.loads(info.read_text())
        assert metadata['source_url']==r.url and metadata['bytes']==PREFIX
        if path.exists():assert hash_file(path)==metadata['sha256']
        if path.exists():return metadata
    part=path.with_suffix('.incomplete')
    offset=part.stat().st_size if part.exists() else 0
    while offset<PREFIX:
        assert shutil.disk_usage(CACHE).free>62*2**30
        end=min(PREFIX,offset+STEP)-1
        for attempt in range(6):
            try:
                with requests.get(r.url,headers={'Range':f'bytes={offset}-{end}'},timeout=(20,75),stream=True) as resp:
                    resp.raise_for_status()
                    assert resp.status_code==206 and resp.headers.get('Content-Range')==f'bytes {offset}-{end}/{r.size}'
                    d=resp.content
                    assert len(d)==end+1-offset
                    with part.open('ab') as w:w.write(d)
                    offset=end+1
                    assert part.stat().st_size==offset
                break
            except requests.RequestException as err:
                print(name,offset,attempt,str(err)[:300],flush=True)
                if attempt==5:raise
                time.sleep(4+attempt)
    with part.open('rb') as f:
        probe=zlib.decompressobj(31).decompress(f.read(8192)).splitlines()
        assert probe[0].startswith(('@'+r.run+'.1 ').encode()) and probe[0].endswith(('/'+str(r.mate)).encode())
        assert probe[2].startswith(b'+') and len(probe[1])==len(probe[3])==151
    assert part.stat().st_size==PREFIX
    result=dict(gsm=r.gsm,run=r.run,mate=r.mate,bytes=PREFIX,source_bytes=r.size,source_url=r.url,
                sha256=hash_file(part),reported=r.reported)
    if info.exists():assert result==metadata
    part.replace(path)
    tmp=info.with_suffix('.partial')
    tmp.write_text(json.dumps(result,indent=2)+'\n');tmp.replace(info)
    print(name,result['sha256'],flush=True)
    return result


def main():
    p=argparse.ArgumentParser()
    p.add_argument('mode',choices=['first','all'])
    p.add_argument('--workers',type=int,choices=[1,2,3,4],default=2)
    a=p.parse_args()
    CACHE.mkdir(exist_ok=True,parents=True)
    (KEEP/'gu').mkdir(exist_ok=True)
    t=roster()
    assert t.groupby(['material','genotype']).size().eq(4).all()
    # Interleave a sorted and a whole sample of every genotype.
    order={'WT':0,'3a1KO':1,'3a1dN':2,'3a2KO':3}
    v=t.assign(priority=t.genotype.map(order)).sort_values(['rep','priority','material','mate'],ascending=[True,True,False,True])
    if a.mode=='first':v=v[:4]
    assert shutil.disk_usage(CACHE).free-PREFIX*len(v)>62*2**30
    with ThreadPoolExecutor(a.workers) as pool:
        output=list(pool.map(get,v.itertuples()))
    write(pd.DataFrame(output),TAB/f'gu_prefix_{a.mode}.tsv')


if __name__=='__main__':main()
