# investigations/polycomb/code/conway_geo.py
"""Identify independent Bap1 perturbation profiles and assay coverage in GEO GSE162739."""
from helpers import *
import requests,re,io,os
from xml.etree import ElementTree as ET
SRC=RET/'conway'
SRC.mkdir(exist_ok=True)
GEO=RET/'specificity/GSE162739_gsm.txt'
def acquisition():
    api='https://www.ebi.ac.uk/ena/portal/api/filereport'
    cols='run_accession,sample_accession,experiment_accession,experiment_title,library_layout,library_strategy,library_source,read_count,base_count,fastq_ftp,fastq_bytes,fastq_md5'
    path=SRC/'ena.tsv'
    if not path.exists():
        r=requests.get(api,params={'accession':'PRJNA682824','result':'read_run','fields':cols,'format':'tsv'},timeout=(20,90))
        print(r.url,r.status_code,flush=True)
        r.raise_for_status()
        path.write_bytes(r.content)
    print(str(path),hash_file(path))
    return read(path)

def details():
    rows=[]
    for s in GEO.read_text().split('^SAMPLE = ')[1:]:
        lines=s.splitlines();gsm=lines[0];title=lines[1].split(' = ')[1]
        if not re.search('K36me2|K119Ub|K27me3|K27ac|input',title,re.I):continue
        if 'ISTMES' in title:continue
        props={t.split(' = ')[1].split(': ')[0]:t.split(': ')[-1] for t in lines if t.startswith('!Sample_characteristics_ch1')}
        bio=re.search('!Sample_relation = BioSample: .+/(SAMN[0-9]+)',s)
        ex=re.search('!Sample_relation = SRA: .+term=(SRX[0-9]+)',s)
        assert bio and ex,(gsm,title)
        aux=[a.split(' = ')[-1] for a in lines if a.startswith('!Sample_supplementary_file')]
        assert len(aux)==1
        method=[a.split(' = ')[-1] for a in lines if a.startswith('!Sample_data_processing') and 'mm10' in a]
        assert method
        rows.append(dict(gsm=gsm,title=title,sample_accession=bio[1],experiment_accession=ex[1],
                         file=aux[0],**props))
    return pd.DataFrame(rows)

def main():
    en=acquisition()
    t=details()
    print(len(t),len(en),t.columns.tolist(),flush=True)
    y=t.merge(en,on=['experiment_accession','sample_accession'],validate='1:m',how='left')
    print(y[['gsm','title','run_accession','library_layout','library_strategy','read_count','base_count']].to_string(index=False))
    assert y.run_accession.notna().all() and y.run_accession.is_unique
    print(y.groupby(['library_strategy','library_layout']).read_count.agg(['size','sum']))
    write(y,TAB/'conway_sources.tsv')
if __name__=='__main__':main()
