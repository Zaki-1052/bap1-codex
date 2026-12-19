# investigations/sequence/gu_ena.py
"""Identify public ENA data for each of the individual cortex and neuronal libraries."""
from gu_tissue import *

if __name__=='__main__':
    project='PRJNA689766'
    assert '/bioproject/'+project in (fetch.DOWN/'GSE164265.soft').read_text()
    url='https://www.ebi.ac.uk/ena/portal/api/filereport?accession='+project+'&result=read_run&fields='
    url+='run_accession,sample_alias,experiment_accession,read_count,base_count,fastq_bytes,fastq_md5,fastq_ftp'
    file=DOWN/'ena.tsv'
    if not file.exists():file.write_bytes(fetch.get(url))
    print(url,hash_file(file))
    s=read(file)
    m=read(TAB/'gu_sequencing.tsv')
    a=m.merge(s,left_on='run',right_on='run_accession',how='left',validate='1:1')
    assert (a.experiment_accession==a.experiment).all() and (a.sample_alias==a.gsm).all()
    assert (a.spots==a.read_count).all() and (a.base_count==a.bases).all() and (a.bases==302*a.spots).all()
    anchors=[]
    for r in a.itertuples():
        paths=r.fastq_ftp.split(';')
        sizes=list(map(int,r.fastq_bytes.split(';')))
        md5s=r.fastq_md5.split(';')
        print(r.gsm,r.run,paths,sizes,flush=True)
        assert len(paths)==len(sizes)==len(md5s)==2
        for mate,(path,size,checksum) in enumerate(zip(paths,sizes,md5s),1):
            assert path.endswith('/'+r.run+'_'+str(mate)+'.fastq.gz') and path.startswith('ftp.sra.ebi.ac.uk/')
            anchors.append(dict(gsm=r.gsm,run=r.run,material=r.material,genotype=r.genotype,rep=r.rep,
                         spots=r.spots,mate=mate,url='https://'+path,size=size,md5=checksum))
    write(pd.DataFrame(anchors),TAB/'gu_ena.tsv')
