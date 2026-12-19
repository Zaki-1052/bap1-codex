# investigations/granule_dna/catalog.py
"""Map the P7 and P21 granule DNA series to the actual public chemical assays."""
from common import *
import sys,re
from xml.etree import ElementTree as ET
sys.path.insert(0,str(R/'investigations/ring_dna'))
import references as ref

DIRECTION=R/'investigations/direction'
HERE=Path(__file__).resolve().parent
TAB=HERE/'results'
KEEP=W/'retained/granule_dna'
TMP=W/'scratch/granule_dna'
DOWN=W/'downloads/granule_dna'
SERIES='GSE329502'
GEO=[f'GSM{x}' for x in range(9705183,9705187)]
ENA='PRJNA1459361'
SRA=[f'SRR{x}' for x in range(38318573,38318581)]


def retrieve(filename,url):
    name=DOWN/filename
    if not name.exists():
        content=ref.get(url)
        if not content:raise IOError(url)
        temporary=name.with_suffix('.partial')
        temporary.write_bytes(content)
        temporary.replace(name)
    print(name.name,name.stat().st_size,url,hash_file(name),flush=True)
    return name,dict(file=filename,url=url,sha256=hash_file(name),bytes=name.stat().st_size)


def samples(soft):
    record=[]
    content=soft.read_text()
    assert '^SERIES = '+SERIES in content and content.count('^SAMPLE = GSM')==4
    for i,gsm in enumerate(GEO):
        text=content.split('^SAMPLE = '+gsm+'\n')[1].split('\n^')[0]
        def get(key):return re.findall('!Sample_'+key+' = (.+)',text)
        def single(k):
            v,=get(k)
            return v
        age=['P7','P21'][i//2]
        cell=['GCP','GC'][i//2]
        chemical=['BS','OxBS'][i%2]
        kind=['5hmC','5mC'][i%2]
        assert single('title')==f'{cell}, {age}, {kind}'
        assert 'age: '+age in get('characteristics_ch1') and 'tissue: Cerebellum' in get('characteristics_ch1')
        treatment=['bisulfite-only','oxidation+bisulfite'][i%2]
        assert 'treatment: '+treatment in get('characteristics_ch1')
        assert 'Assembly: mm10' in get('data_processing')
        assert 'oxBS-treated samples' in ' '.join(get('data_processing'))
        assert single('library_strategy')=='Bisulfite-Seq' and 'Public on ' in single('status')
        experiment,=re.findall(r'SRX[0-9]+',' '.join(get('relation')))
        url=single('supplementary_file_3').replace('ftp:','https:')
        assert url.endswith(gsm+'_'+age+'_'+cell+'_'+kind+'_CpG.bw')
        record.append(dict(gsm=gsm,stage=age,cell=cell,channel=chemical,treatment=treatment,
              title=single('title'),experiment=experiment,track=kind,track_url=url))
    return pd.DataFrame(record)


def archive(xml):
    rows=[]
    for pack in ET.parse(xml).iter('EXPERIMENT_PACKAGE'):
        ex=pack.find('EXPERIMENT')
        experiment=ex.get('accession')
        gsm,=re.findall(r'GSM[0-9]+',ex.findtext('TITLE'))
        lib=ex.find('DESIGN/LIBRARY_DESCRIPTOR')
        assert lib.find('LIBRARY_LAYOUT/PAIRED') is not None
        assert lib.findtext('LIBRARY_STRATEGY')=='Bisulfite-Seq'
        for run in pack.iter('RUN'):
            accession=run.get('accession')
            f,=[k for k in run.iter('SRAFile') if k.get('semantic_name')=='SRA Normalized']
            raw=[j for j in run.iter('SRAFile') if j.get('supertype')=='Original']
            url=f.get('url')
            assert url==f'https://sra-pub-run-odp.s3.amazonaws.com/sra/{accession}/{accession}'
            row=dict(gsm=gsm,experiment=experiment,name=lib.findtext('LIBRARY_NAME'),
                     run=accession,spots=int(run.get('total_spots')),bases=int(run.get('total_bases')),
                     archive=url,archive_bytes=int(f.get('size')),md5=f.get('md5'),
                     original='|'.join(sorted(k.get('filename') for k in raw)))
            rows.append(row)
    # Querying by run can return the entire experiment package for
    # both lanes. Collapse only exact duplicate rows, then demand one
    # record per run and exactly two different lanes of one library.
    v=pd.DataFrame(rows)
    print('SRA multiplicities',v.groupby('run').size().to_dict())
    v=v.drop_duplicates().sort_values('run')
    assert v.run.is_unique
    for gsm,q in v.groupby('gsm'):
        assert q.name.eq(gsm).all() and q.experiment.nunique()==1
        assert sorted(set(re.findall(r'_L(00[12])_', ' '.join(q.original))))==['001','002']
        assert len(set(re.findall(r'([^| ]+)_L00[12]_', ' '.join(q.original))))==1
    return v


def main():
    DOWN.mkdir(exist_ok=True)
    TAB.mkdir(exist_ok=True)
    registry=[]
    targets=[(SERIES+'.soft',ref.series(SERIES)[0]),
             ('sra.xml','https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=sra&id='+','.join(SRA)+'&retmode=xml'),
             ('ena.tsv','https://www.ebi.ac.uk/ena/portal/api/filereport?accession='+ENA+'&result=read_run&fields='+
              'run_accession,sample_alias,experiment_accession,read_count,base_count,fastq_bytes,fastq_md5,fastq_ftp')]
    for name,url in targets:
        _,entry=retrieve(name,url)
        registry.append(entry)
    write(pd.DataFrame(registry),TAB/'metadata.tsv')
    a=samples(DOWN/targets[0][0])
    b=archive(DOWN/'sra.xml')
    assert list(b.run)==SRA and b.groupby('gsm').size().eq(2).all()
    c=read(DOWN/'ena.tsv')
    q=a.merge(b,on=['gsm','experiment'],how='outer',validate='1:m').merge(c,left_on='run',
             right_on='run_accession',how='outer',validate='1:1').sort_values('run')
    assert q.gsm.eq(q.sample_alias).all() and q.experiment.eq(q.experiment_accession).all()
    assert q.bases.eq(q.base_count).all() and q.spots.eq(q.read_count).all()
    assert q.gsm.tolist()==[g for g in GEO for i in range(2)]
    q['cycles']=q.bases/(2*q.spots)
    print(q[['gsm','stage','channel','run','spots','cycles','archive_bytes','original']].to_string(index=False))
    print(q.groupby('channel')[['archive_bytes','spots']].sum())
    write(q,TAB/'runs.tsv')


if __name__=='__main__':main()
