# investigations/fragments/me1_mirror.py
"""Use the NCBI-listed S3 mirror of the same SRA Normalized file for H3K27me1LateMut4."""
import align
from align import ET,RAW,DATA
from common import read
from argparse import ArgumentParser

RUN='SRR37101534'
source=align.fetch


def mirror(path,url,size,md5):
    records=[f for x in sorted(RAW.glob('sra_part*.xml')) for e in ET.parse(x).iter('RUN') if e.get('accession')==RUN
             for f in e.iter('SRAFile') if f.get('semantic_name')=='SRA Normalized']
    assert len(records)==1
    rec=records[0]
    assert path.name==RUN+'.sra' and rec.get('url')==url and rec.get('md5')==md5 and int(rec.get('size'))==size
    assert size==1842661080 and md5=='ade717b7ee553cbab08d74a03c1aaa79'
    portable=[f.get('url') for f in rec.findall('Alternatives') if f.get('url')=='https://sra-pub-run-odp.s3.amazonaws.com/sra/'+RUN+'/'+RUN]
    assert len(portable)==1
    align.log('same normalized archive',url,portable[0],size,md5)
    return source(path,portable[0],size,md5)


if __name__=='__main__':
    p=ArgumentParser()
    p.add_argument('--threads',type=int,required=True)
    a=p.parse_args()
    assert 1<=a.threads<=12
    tab=read(DATA/'public_metadata.tsv')
    r=next(tab.loc[tab.run_accession==RUN].itertuples())
    assert r.public_name=='H3K27me1LateMut4' and r.xml_title=='H3K27me1_late_mutant' and r.spots==33000535
    align.fetch=mirror
    align.log('base implementation',align.hash_file(align.Path(align.__file__)),'index',align.INDEX)
    align.collect(r,a.threads)
