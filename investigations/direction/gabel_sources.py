# investigations/direction/gabel_sources.py
"""Obtain only the CG summaries for the Gabel cerebellar Dnmt3a series and its two WT comparators."""
from common import *
import gzip
import subprocess
import openpyxl

LOCAL=W/'downloads/direction'
OUTCOME=R/'investigations/direction/results'
GEO='https://ftp.ncbi.nlm.nih.gov/geo'
SUPP='https://pmc-oa-opendata.s3.amazonaws.com/PMC4480648.1/NIHMS664235-supplement-Supp_Table_S1.xlsx'


def get(url):
    dst=LOCAL/url.split('/')[-1]
    if not dst.exists():
        tmp=dst.with_suffix(dst.suffix+'.part')
        subprocess.run(['curl','--fail','--location','--silent','--show-error','--retry','4','--connect-timeout','30',
                        '--max-time','800','--output',tmp,url],check=True)
        tmp.replace(dst)
    print(dst.name,dst.stat().st_size,hash_file(dst),flush=True)
    return dst


def acquire():
    LOCAL.mkdir(exist_ok=True)
    supp=get(SUPP)
    wb=openpyxl.load_workbook(supp,data_only=True,read_only=True)
    print(wb.sheetnames)
    for name,n in [('Dnmt3a cKO_Bisulfite-seq_Reads',8),('Bisulfite-Seq_Dataset_Summary',10)]:
        for row in wb[name].iter_rows(max_row=n,values_only=True):
            print([v for v in row if v is not None][:20],flush=True)
    files=[]
    for series,count in [('GSE67292',4),('GSE60062',2)]:
        origin=GEO+'/series/'+series[:-3]+'nnn/'+series+'/soft/'+series+'_family.soft.gz'
        md=get(origin)
        with gzip.open(md,'rt') as f:
            blocks=f.read().split('^SAMPLE = ')[1:]
        assert len(blocks)==count
        for block in blocks:
            gsm=block.splitlines()[0]
            def terms(prefix):
                return [row.split(' = ',1)[1] for row in block.splitlines() if row.startswith('!Sample_'+prefix)]
            url,=[f for f in terms('supplementary_file_') if '_CG' in f]
            title,=terms('title =')
            assert url.startswith('ftp://ftp.ncbi.nlm.nih.gov/geo/samples/') and url.split('/')[-1].startswith(gsm+'_')
            age,=[r[5:] for r in terms('characteristics_ch1 =') if r.startswith('age: ')]
            gt,=[r[10:] for r in terms('characteristics_ch1 =') if r.startswith('genotype: ')]
            assert 'Genome_build: mm9' in terms('data_processing =')
            url=url.replace('ftp://','https://')
            src=get(url)
            with gzip.open(src,'rt') as h:
                for _ in range(3):print(h.readline().rstrip())
            files.append(dict(series=series,gsm=gsm,title=title,age=age,genotype=gt,assembly='mm9',url=url,
                             name=src.name,bytes=src.stat().st_size,sha256=hash_file(src),metadata=origin,
                             hash_metadata=hash_file(md),paper=SUPP,hash_paper=hash_file(supp)))
    z=pd.DataFrame(files)
    assert z.gsm.tolist()==['GSM'+str(i) for i in [1643930,1643931,1643932,1643933,1464464,1464465]]
    print(z.iloc[:,:6])
    write(z,OUTCOME/'gabel_inputs.tsv')


if __name__=='__main__':acquire()
