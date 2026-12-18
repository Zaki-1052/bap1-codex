# investigations/ring_dna/li_sources.py
"""Separate the published MethylC samples from earlier superseded libraries in GSE141587."""
from fetch import *
import zlib

OLD=list(range(4209238,4209242))
LATE=list(range(6346236,6346240))
DAY0=list(range(5050891,5050899))


def preview(row):
    with requests.get(row['url'],headers={'Range':'bytes=0-50000'},timeout=(30,60),stream=True) as r:
        r.raise_for_status()
        assert r.status_code in (200,206)
        data=next(r.iter_content(32768))
        text=zlib.decompressobj(31).decompress(data).decode()
    print(row['gsm'],len(data),text.splitlines()[:4],flush=True)


def check():
    meta=(DOWN/'GSE141587.soft').read_text()
    source=samples('GSE141587',LATE+DAY0+OLD)
    lab=openpyxl.load_workbook(DOWN/'elife-66909-supp1.xlsx',read_only=True,data_only=True)
    metrics={x[0]:x[1:3] for x in lab['MethylC-seq'].iter_rows(min_row=2,values_only=True) if x[0]}
    print(metrics)
    lab.close()
    for i,row in enumerate(source):
        n=int(row['gsm'][3:])
        body=meta.split('^SAMPLE = '+row['gsm']+'\n')[1].split('\n^')[0]
        note=re.findall('!Sample_description = (.+)',body)
        machine=re.findall('!Sample_instrument_model = (.+)',body)
        assert '1-based' in body and 'allc' in body.lower()
        assert len(machine)==1
        row['instrument']=machine[0]
        row['note']=' | '.join(note)
        if n in OLD:
            assert 'not used in the manuscript' in row['note']
            row['published']=False
        else:
            assert not note and machine[0]=='Illumina NovaSeq 6000'
            name=row['title'].split('MethylC-seq_')[1]
            num,reads=metrics[name]
            row.update(published=True,pooled=num,raw_reads=reads)
            assert num==(2 if n in LATE else 1)
            assert 'excitatory pyramidal neurons' in row['sample']
    assert len(metrics)==len(LATE+DAY0)
    with ThreadPoolExecutor(3) as ex:
        files=list(ex.map(size_of,source[:12]))
    write(pd.DataFrame(files+source[12:]),TAB/'li_methylc_sources.tsv')
    print(pd.DataFrame(files)[['gsm','title','pooled','raw_reads','size']].to_string(index=False))
    print('total bytes',sum(x['size'] for x in files))
    preview(files[0])
    preview(files[4])
    # Small region lists have both BED and XLSX releases. Preserve the original coordinate systems.
    links=re.findall('!Series_supplementary_file = (.+)',meta)
    keep=['supplementary_files_README','MethylCseq_','ChIPseq_differential_H3K27me3_P39_']
    urls=[x.replace('ftp:','https:') for x in links if any(k in x for k in keep)]
    assert len(urls)==9 and all(x.startswith('https://ftp.ncbi.nlm.nih.gov/geo/series/GSE141nnn/GSE141587/') for x in urls)
    m=[save(url,url.split('/')[-1]) for url in urls]
    write(pd.DataFrame(m),TAB/'li_regions_bed.tsv')
    for r in m:
        if r['file'].endswith('.bed.gz'):
            with gzip.open(DOWN/r['file'],'rt') as h:print(r['file'],h.readline().strip())
    print((DOWN/'GSE141587_supplementary_files_README.txt').read_text()[:5000])


if __name__=='__main__':check()
