# reviews/mixture_critique/download.py
"""Read the public sample protocols and retrieve unaltered Laas CpG tracks."""
from pathlib import Path
import io
import os
import hashlib
import urllib.request as web
from urllib.parse import urlencode
from time import sleep
import pandas as pd
import pyBigWig as bw

out = Path(os.environ['REVIEW'])/'results'
keep = Path(os.environ['WORK'])/'retained/mixture_critique'
keep.mkdir(exist_ok=True)
print('pyBigWig', bw.__version__)
treatments = ['bisulfite-only','oxidation+bisulfite']*2


def fetch(url):
    for trial in range(3):
        try:
            with web.urlopen(url,timeout=100) as f:
                data = f.read(150_000_000)
                assert len(data)<150_000_000
                if 'Content-Length' in f.headers:
                    assert len(data)==int(f.headers['Content-Length'])
                return data
        except (OSError, AssertionError) as e:
            print('Failed',url,trial,repr(e))
            if trial==2: raise
            sleep(1)


def anchor(data,match):
    lines=[line for line in data.splitlines() if match in line]
    if len(lines)!=1:
        raise ValueError((match,lines))
    return lines[0].split(' = ',1)[1]


def main():
    items=[]
    for i in range(4):
        gsm=f'GSM{9705183+i}'
        meta=f'https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc={gsm}&targ=self&form=text&view=full'
        data=fetch(meta)
        entry=data.decode('utf-8')
        assert anchor(entry,'!Sample_geo_accession')==gsm
        assert anchor(entry,'!Sample_status').startswith('Public')
        assert anchor(entry,'Assembly:')=='Assembly: mm10'
        treatment=anchor(entry,'treatment:').split(': ')[1]
        assert treatment==treatments[i]
        title=anchor(entry,'!Sample_title')
        link=anchor(entry,'CpG.bw').replace('ftp:','https:')
        assert link.startswith(f'https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM9705nnn/{gsm}/suppl/{gsm}_')
        record=dict(sample=gsm,metadata=meta,metadata_sha256=hashlib.sha256(data).hexdigest(),
                    title=title,treatment=treatment,experiment_accession=anchor(entry,'SRA:').split('term=')[1],
                    link=link,track=link.split('/')[-1])
        print(record)
        items.append(record)
    table=pd.DataFrame(items)
    fields=['study_accession','run_accession','experiment_accession','sample_title','first_public','library_layout',
            'base_count','read_count','fastq_bytes','fastq_ftp','fastq_md5','sra_bytes']
    ena='https://www.ebi.ac.uk/ena/portal/api/search?'+urlencode(
        dict(result='read_run',fields=','.join(fields),format='tsv',query='study_accession="PRJNA1459361"'))
    print(ena)
    runs=pd.read_csv(io.BytesIO(fetch(ena)),sep='\t')
    assert runs.run_accession.is_unique and len(runs)==8
    combined=table[['sample','title','treatment','experiment_accession']].merge(runs,on='experiment_accession',validate='1:m')
    assert len(combined)==8 and (combined.title==combined.sample_title).all()
    combined.sort_values('run_accession').to_csv(out/'laas_runs.tsv',sep='\t',index=False)
    print(combined[['sample','run_accession','base_count','read_count','fastq_bytes','sra_bytes']].to_string(index=False))
    for item in items:
        path=keep/item['track']
        content=path.read_bytes() if path.exists() else fetch(item['link'])
        item.update(bytes=len(content),sha256=hashlib.sha256(content).hexdigest())
        if not path.exists():
            stage=path.with_suffix('.partial')
            stage.write_bytes(content)
        else: stage=path
        assert hashlib.sha256(stage.read_bytes()).hexdigest()==item['sha256']
        with bw.open(str(stage)) as f:
            assert f.isBigWig() and f.chroms('chr1')==195471971
            print(item['track'],item['bytes'],item['sha256'],f.header(),f.intervals('chr1',0,4000000)[:5])
        if stage!=path: stage.rename(path)
    hashes=out/'laas_tracks.tsv'
    if hashes.exists():
        assert list(pd.DataFrame(items).sha256)==list(pd.read_csv(hashes,sep='\t').sha256)
    pd.DataFrame(items).to_csv(hashes,sep='\t',index=False)


if __name__=='__main__': main()
