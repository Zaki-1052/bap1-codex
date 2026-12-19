# investigations/nanopore/fetch_ace.py
"""Download only the three public ACE-seq series-level processed tables. Enforce the additional space margin."""
import re
from fetch import get,urls,DL,write,TAB,pd,disk
from data import verify

GEO='https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE116016&targ=all&form=text&view=full'
EXPECTED={'TetTKO.ESC':267374655,'WT.ESC':276322790,'WT.Neuron':311551398}


def main():
    if not (DL/'GSE116016.soft').exists():disk(5*2**30)
    soft=get(GEO,'GSE116016.soft').read_text()
    assert '!Series_pubmed_id = 30295673' in soft
    info=[]
    for s in soft.split('^SAMPLE = ')[1:]:
        fields=[s.splitlines()[0]]
        for key in ['title','characteristics_ch1','data_processing','supplementary_file_1']:
            fields.append(' | '.join(row.split(' = ',1)[1] for row in s.splitlines() if row.startswith('!Sample_'+key+' = ')))
        info.append(fields)
    frame=pd.DataFrame(info,columns=['sample','title','description','processing','file'])
    assert len(frame)==6 and frame.processing.str.contains('mm9').all() and frame.file.eq('NONE').all()
    write(frame,TAB/'ace_samples.tsv')
    for k,n in EXPECTED.items():
        name=f'GSE116016_ACE-Seq_{k}.mm9_CG.txt.gz'
        url,=[row.split(' = ')[1].replace('ftp://','https://') for row in soft.splitlines()
              if row.startswith('!Series_supplementary_file = ') and row.endswith(name)]
        if not (DL/name).exists(): disk(5*2**30+n)
        f=get(url,name,n)
        if (TAB/'ace_sources.tsv').exists():verify(f,TAB/'ace_sources.tsv')
    write(pd.DataFrame(urls),TAB/'ace_sources.tsv')


if __name__=='__main__':main()
