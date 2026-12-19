# investigations/sequence/gu_tissue.py
"""Recover the second published P21 cortex analysis in GSE164265 and its assay metadata."""
from common import *
import sys,io,openpyxl,re
from xml.etree import ElementTree as ET
from sources import HERE,TAB,SRC,REF,urljoin,KEEP
sys.path.insert(0,str(R/'investigations/ring_dna'))
import fetch
GSM=list(range(5005415,5005423))
NUCLEI=list(range(5683981,5683989))
DOWN=SRC/'gu'
FIELDS=['WT','3a1KO','3a2KO','3a1dN']
EXPECTED=['Wild type','Dnmt3a1-/-','Dnmt3a2-/-','Dnmt3a1_delta_N']


def tables():
    doc=ET.parse(REF/'PMC9295050.xml')
    url=(REF/'PMC9295050.source').read_text().strip()
    paths={t.get('{http://www.w3.org/1999/xlink}href') for t in doc.iter('media')}
    f,=[p for p in paths if p and 'Sup_tables_1-2.xlsx' in p]
    src=urljoin(url,f)
    dest=DOWN/f
    if not dest.exists():
        file=fetch.get(src)
        openpyxl.load_workbook(io.BytesIO(file),read_only=True)
        dest.write_bytes(file)
    b=openpyxl.load_workbook(dest,read_only=True,data_only=True)
    print([(k.title,k.max_row,k.max_column) for k in b],flush=True)
    write(pd.DataFrame([dict(url=src,file=f,sha256=hash_file(dest))]),TAB/'gu_control_file.tsv')


def roster():
    text=(fetch.DOWN/'GSE164265.soft').read_text()
    import hashlib
    obs=[]
    for i,ident in enumerate(GSM+NUCLEI):
        title='GSM'+str(ident)
        block=text.split('^SAMPLE = '+title+'\n')[1].split('\n^')[0]
        row={k:re.findall('!Sample_'+k+' = (.+)',block) for k in
               ['characteristics_ch1','relation','title','data_processing','extract_protocol_ch1']}
        t='Cortex_BS' if i<8 else 'Neuron nuclei_Me'
        name=FIELDS[(i%8)//2]+'_'+t+'_'+str(1+i%2)
        assert row['title']==[name] and 'genotype: '+EXPECTED[(i%8)//2] in row['characteristics_ch1']
        assert 'developmental stage: postnatal day 21' in row['characteristics_ch1']
        assert 'Genome_build: mm9' in row['data_processing'] and 'EM-Seq' in ''.join(row['data_processing'])
        sid,=re.findall(r'SRX[0-9]+',' '.join(row['relation']))
        obs.append(dict(gsm=title,title=name,experiment=sid,material='cortex' if i<8 else 'neurons',
                   genotype=FIELDS[(i%8)//2],rep=1+i%2,emseq_protocol='Enzymatic Methyl-seq' in ' '.join(row['extract_protocol_ch1'])))
    return pd.DataFrame(obs)


def runs():
    rows=[]
    for j,block in enumerate([roster()[:8],roster()[8:]]):
        path=DOWN/f'runs_{j}.xml'
        url='https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=sra&id='+','.join(block.experiment)+'&retmode=xml'
        if not path.exists():
            content=fetch.get(url)
            xml=ET.fromstring(content)
            assert xml.findall('.//RUN')
            path.write_bytes(content)
        for ex in ET.parse(path).iter('EXPERIMENT_PACKAGE'):
            ref=ex.find('EXPERIMENT')
            exp=ref.get('accession')
            gsm=block[block.experiment==exp].gsm.item()
            assert gsm in ref.findtext('TITLE') or gsm in ex.find('SAMPLE').get('alias')
            for run in ex.iter('RUN'):
                name=run.get('accession')
                sr=[d for d in run.iter('SRAFile') if d.get('semantic_name')=='SRA Normalized']
                assert len(sr)==1
                raw=[r for r in run.iter('SRAFile') if r.get('supertype')=='Original']
                record=dict(experiment=exp,run=name,spots=int(run.get('total_spots')),bases=int(run.get('total_bases')),
                            archive=sr[0].get('url'),bytes=int(sr[0].get('size')),md5=sr[0].get('md5'),
                            xml=file_key(path),xml_url=url,original_files=len(raw))
                for i,r in enumerate(raw):
                    for k in ['filename','url','size','md5']:record[k+str(i+1)]=r.get(k)
                rows.append(record)
    z=roster().merge(pd.DataFrame(rows),on='experiment',how='left',validate='1:m')
    assert z.run.is_unique and z.run.notna().all()
    print(z[['gsm','title','run','spots','bases','bytes','original_files']].to_string(index=False))
    write(z,TAB/'gu_sequencing.tsv')


def file_key(path):
    return hash_file(path)


def transfer():
    study=fetch.samples('GSE164265',GSM)
    records=list(map(fetch.size_of,study))
    print('bytes',sum(i['size'] for i in records),flush=True)
    assert fetch.shutil.disk_usage(W).free-sum(i['size'] for i in records)>64*2**30
    write(pd.DataFrame(records),TAB/'gu_cortex_sources.tsv')
    with fetch.ThreadPoolExecutor(2) as t:
        data=list(t.map(fetch.retrieve,records))
    write(pd.DataFrame(data),TAB/'gu_cortex_checked.tsv')


if __name__=='__main__':
    import argparse
    DOWN.mkdir(exist_ok=True)
    p=argparse.ArgumentParser()
    p.add_argument('mode',choices=['tables','transfer','runs'])
    a=p.parse_args()
    if a.mode=='runs':runs()
    elif a.mode=='tables':tables()
    else:transfer()
