# investigations/nuclear/run_inventory.py
"""Match the public cerebellar perturbation series to their single-run records."""
from sources import *

URL="https://www.ebi.ac.uk/ena/portal/api/filereport"
COLUMNS="run_accession,sample_accession,experiment_accession,experiment_title,library_layout,fastq_ftp,fastq_bytes,fastq_md5,read_count,base_count"
def match(series,d):
    key=re.findall('BioProject: https://www.ncbi.nlm.nih.gov/bioproject/(PRJNA[0-9]+)',(PUB/(series+'.txt')).read_text())
    assert len(key)==1
    p=get(URL,series+'_runs.tsv',b'run_accession',dict(accession=key[0],result='read_run',format='tsv',fields=COLUMNS))
    z=read(p)
    assert z.run_accession.is_unique
    m=d[d.series.eq(series)].copy()
    m['experiment_accession']=m.relation.str.extract(r'term=(SRX[0-9]+)')
    m['sample_accession']=m.relation.str.extract(r'biosample/(SAMN[0-9]+)')
    assert m.experiment_accession.notna().all() and m.sample_accession.notna().all()
    merged=m.merge(z,on=['experiment_accession','sample_accession'],validate='one_to_many',how='outer',indicator=True)
    print(series,merged._merge.value_counts(),flush=True)
    assert merged._merge.eq('both').all()
    merged['bioproject']=key[0]
    merged['fastq_size']=merged.fastq_bytes.map(lambda s:sum(map(int,str(s).split(';'))) if pd.notna(s) else np.nan)
    print(merged.groupby(['series','library_layout'])[['base_count','fastq_size']].sum(),flush=True)
    return merged.drop(columns='_merge')

if __name__=='__main__':
    d=read(TAB/'public_samples.tsv.gz')
    parts=[match(k,d) for k in ['GSE339012','GSE339044','GSE339018']]
    write(pd.concat(parts),TAB/'external_runs.tsv.gz')
    write(pd.DataFrame(requests_log),TAB/'runs_sources.tsv')
