# investigations/nanopore/fetch.py
"""Download the public processed files and reference data, audit sample provenance."""
from pathlib import Path
import os
from datetime import datetime, timezone
import re
import hashlib
import shutil
import time
import requests
import pandas as pd
from common import write,hash_file

DL = Path(os.environ['DL'])
TAB = Path(__file__).resolve().parent/'results'
SOFT = 'https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE279860&targ=all&form=text&view=full'
GEO = 'https://ftp.ncbi.nlm.nih.gov/geo/series/GSE279nnn/GSE279860/suppl/filelist.txt'
UCSC = 'https://hgdownload.soe.ucsc.edu/goldenPath/'
SRA = 'https://www.ncbi.nlm.nih.gov/Traces/sra-db-be/runinfo?acc=PRJNA1144670'
ENAREP = ('https://www.ebi.ac.uk/ena/portal/api/filereport?accession=PRJNA1144670&result=read_run'
          '&fields=sample_accession,experiment_accession,run_accession,read_count,base_count,'
          'submitted_format,submitted_bytes,submitted_ftp,fastq_bytes,sra_bytes&format=tsv')
urls = []


def disk(needed=0):
    free = shutil.disk_usage(DL).free
    if free < 60 * 2**30 + needed:
        raise RuntimeError(f'guarded download, {free} free, {needed} expected')


def get(url,name,expected=None,md5=None):
    path = DL/name
    print(datetime.now(timezone.utc).isoformat(),url,flush=True)
    if not path.exists():
        part = path.with_name(path.name+'.part')
        for trial in range(4):
            try:
                disk(expected or 0)
                with requests.get(url,stream=True,timeout=(20,120)) as response:
                    response.raise_for_status()
                    if 'Content-Length' in response.headers and 'Content-Encoding' not in response.headers:
                        length = int(response.headers['Content-Length'])
                        if expected is not None: assert length == expected
                        else: expected = length
                        disk(expected)
                    with open(part,'wb') as f:
                        for i,chunk in enumerate(response.iter_content(1024*1024)):
                            if not i%32: disk()
                            f.write(chunk)
                if expected is not None: assert part.stat().st_size == expected
                part.replace(path)
                break
            except requests.RequestException as ex:
                print('failed attempt',trial+1,ex,flush=True)
                if trial == 3: raise
                time.sleep(5*(trial+1))
    n = path.stat().st_size
    if expected is not None: assert n == expected
    with open(path,'rb') as handle:
        obs_md5 = hashlib.file_digest(handle,'md5').hexdigest()
    if md5 is not None: assert obs_md5 == md5
    entry = dict(name=name,bytes=n,sha256=hash_file(path),md5=obs_md5,md5_provided=md5 is not None,
                 url=url,modified_utc=datetime.fromtimestamp(path.stat().st_mtime,timezone.utc).isoformat())
    print('verified',entry,flush=True)
    urls.append(entry)
    return path


def metadata():
    soft = get(SOFT,'GSE279860.soft').read_text()
    listing = pd.read_table(get(GEO,'filelist.txt')).set_index('Name')
    geo = []
    for record in soft.split('^SAMPLE = ')[1:]:
        sample = record.splitlines()[0]
        def values(key):
            return [s.split(' = ',1)[1] for s in record.splitlines() if s.startswith('!Sample_'+key+' = ')]
        url, = values('supplementary_file_1')
        name = url.split('/')[-1]
        mice = re.fullmatch(sample+r'_CBM_([23])_rep([12])\.masked\.bed\.gz',name)
        mouse,lib = mice.groups()
        assert values('title') == [f'Nanopore whole genome cytosine modifications (CBM{mouse}_{lib})']
        assert values('source_name_ch1') == ['Cerebellum']
        assert {'Sex: Female','age: 8 weeks'} <= set(values('characteristics_ch1'))
        assert 'Assembly: mm39' in values('data_processing')
        exp = sorted(s.split('=')[-1] for s in values('relation') if s.startswith('SRA:'))
        assert len(exp)==2
        bio, = [s.split('/')[-1] for s in values('relation') if s.startswith('BioSample:')]
        geo.append(dict(sample=sample,mouse=mouse,tech=lib,name=name,bytes=listing.at[name,'Size'],
                        url=url.replace('ftp://','https://'),biosample=bio,sra_a=exp[0],sra_b=exp[1],
                        characteristics=' | '.join(values('characteristics_ch1')),description=' | '.join(values('description'))))
    x = pd.DataFrame(geo)
    assert list(x['sample']) == [f'GSM858210{i}' for i in range(2,6)]
    assert list(zip(x.mouse,x.tech)) == [('2','1'),('2','2'),('3','1'),('3','2')]
    assert x.groupby('mouse').biosample.nunique().eq(1).all() and x.biosample.nunique() == 2
    write(x,TAB/'samples.tsv')
    return x


def references():
    for code,ref in [('mm10/liftOver','mm10ToMm39.over.chain.gz'),('mm39/liftOver','mm39ToMm10.over.chain.gz'),
                     ('mm39/bigZips','mm39.2bit')]:
        base = UCSC+code+'/'
        md5s = get(base+'md5sum.txt',code.replace('/','_')+'_md5.txt').read_text()
        listed = [s.split()[0] for s in md5s.splitlines() if s.split()[-1] == ref]
        # The mm10 directory index lists this chain, but its checksum table omitted it at retrieval.
        if not listed: assert ref == 'mm10ToMm39.over.chain.gz'
        get(base+ref,ref,md5=listed[0] if listed else None)


def main():
    geo = metadata()
    for x in geo.itertuples():
        get(x.url,x.name,x.bytes)
    references()
    get(SRA,'sra_runinfo.csv')
    get(ENAREP,'ena_runs.tsv')
    table = pd.DataFrame(urls)
    past = TAB/'downloads.tsv'
    if past.exists():
        prev = pd.read_table(past)
        static = table.name.str.contains('bed.gz|chain.gz|2bit')
        assert (prev.set_index('name').loc[table.loc[static,'name'],'sha256'].values == table.loc[static,'sha256']).all()
    write(table,past)
    print('bytes',table.bytes.sum(),'free',shutil.disk_usage(DL).free)


if __name__ == '__main__':
    main()
