# investigations/nanopore/archive.py
"""Check official archived forms, study supplements and anonymous access without restoring any data."""
from fetch import get,urls,TAB,DL,pd,write
import requests
import re
from zipfile import ZipFile
from xml.etree import ElementTree as ET
import gzip
import io


def papers():
    for i,ext in enumerate(['docx','pdf','pdf','pdf','pdf'],1):
        url=f'https://pmc-oa-opendata.s3.amazonaws.com/PMC11830040.1/42003_2025_7681_MOESM{i}_ESM.{ext}'
        path=get(url,f'MOESM{i}.{ext}')
        if i==1:
            with ZipFile(path) as f:
                assert f.testzip() is None
                xml=ET.fromstring(f.read('word/document.xml'))
            tables=[]
            for j,tbl in enumerate(xml.findall('.//{*}tbl'),1):
                rows=[]
                for tr in tbl.findall('{*}tr'):
                    row=[]
                    for tc in tr.findall('{*}tc'):
                        row.append(''.join(n.text or '' for n in tc.iterfind('.//{*}t')))
                    rows.append(row)
                print('S'+str(j),rows[:3])
                tables.append('S'+str(j)+'\n'+'\n'.join('\t'.join(row) for row in rows))
            (DL/'supplement_tables.txt').write_text('\n\n'.join(tables))
        else: assert path.read_bytes().startswith(b'%PDF')


def available():
    # Query the official data locator. Locality lists source BAMs even when they require rehydration.
    sra=pd.read_csv(DL/'sra_runinfo.csv')
    ena=pd.read_table(DL/'ena_runs.tsv')
    geo=pd.read_table(TAB/'samples.tsv')
    ids=[]
    for row in geo.itertuples():
        for exp in [row.sra_a,row.sra_b]:
            sub=sra[sra.Experiment==exp]
            assert sub.BioSample.item()==row.biosample
            assert sub.Run.item()==ena.loc[ena.experiment_accession==exp,'run_accession'].item()
            ids.append((sub.Run.item(),row.sample))
    ids += [(run,'commercial_reference') for run in sra.loc[sra.TaxID==9606,'Run']]
    assert len(ids)==13  # Four Zymo BAM runs plus an additional ZM1 source archive.
    api='https://locate.ncbi.nlm.nih.gov/sdl/2/'
    query='?'+('&'.join('acc='+run for run,_ in ids))
    locality=get(api+'locality'+query,'locality.json')
    import json
    rows=[]
    for item in json.loads(locality.read_text()):
        assert item['status']==200
        run=item['accession']
        for entry in item['files']:
            where=entry['locality']
            rows.append(dict(run=run,sample=dict(ids)[run],file_type=entry['type'],name=entry['name'],
                             bytes=entry['size'],archive_md5=entry['md5'],locations=len(where),
                             needs_restore=sum(bool(loc.get('rehydrationRequired',False)) for loc in where)))
    files=pd.DataFrame(rows).sort_values(['sample','run','file_type'])
    assert files.run.nunique()==len(ids)
    write(files,TAB/'archive.tsv')
    print(files.to_string(index=False))
    print(files.groupby(['file_type','needs_restore']).bytes.sum())
    # Verify the format from the first bytes of public archives. Keep only file-type summaries.
    # A small HTTP range avoids a multi-terabyte transfer. Never request a cloud restore.
    for x in files[(files.file_type=='source')&(files.locations>files.needs_restore)].itertuples():
        assert x.sample.startswith('GSM') or x.run=='SRR31880708'
        meta=requests.get(api+'retrieve?acc='+x.run,timeout=40)
        meta.raise_for_status()
        e,=[f for f in meta.json()['result'][0]['files'] if f['type']=='source']
        assert e['name']==x.name and e['md5']==x.archive_md5
        loc=e['locations'][0]
        link=loc['link']
        if not re.fullmatch(r'https://sra-pub-src-\d+\.s3\.amazonaws\.com/SRR\d+/[^?]+',link):
            print('No anonymous link checked',x.run)
            continue
        with requests.get(link,stream=True,headers={'Range':'bytes=0-65535'},timeout=30) as r:
            if r.status_code!=206:
                print('Unavailable range',x.run,r.status_code)
                continue
            assert len(r.content)==65536
            b=io.BytesIO(r.content)
            if r.content[:2]==b'\x1f\x8b': b=gzip.GzipFile(fileobj=b)
            buf=b.read(8192)
            print('archive header',x.run,r.headers['Content-Range'],buf[257:262]==b'ustar',
                  'contains fast5 or pod5 in first 8 kiB',b'.fast5' in buf,b'.pod5' in buf)


if __name__=='__main__':
    papers()
    available()
    write(pd.DataFrame(urls),TAB/'archive_sources.tsv')
