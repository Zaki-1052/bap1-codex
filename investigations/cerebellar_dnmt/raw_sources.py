# investigations/cerebellar_dnmt/raw_sources.py
"""Obtain only the four Dnmt3a series paired reads and verify identity."""
from study import *
import hashlib
import gzip
import subprocess
import time

def main():
    md=read(OUT/'raw_metadata.tsv').sort_values('run_accession')
    assert md.experiment_accession.tolist()==['SRX'+str(968945+i) for i in range(4)]
    assert md.library_layout.tolist()==['PAIRED']*4
    manifest=read(UP/'gabel_inputs.tsv').iloc[:4]
    geo=W/'downloads/direction/GSE67292_family.soft.gz'
    assert hash_file(geo)==manifest.hash_metadata.iloc[0]
    with gzip.open(geo,'rt') as stream:
        text=stream.read().split('^SAMPLE = ')[1:]
    receipts=[]
    for row,block,gsm in zip(md.itertuples(),text,manifest.gsm,strict=True):
        assert block.splitlines()[0]==gsm
        assert 'term='+row.experiment_accession in block and '/'+row.sample_accession in block
        for mate,(link,md5,size) in enumerate(zip(row.fastq_ftp.split(';'),row.fastq_md5.split(';'),
                                          row.fastq_bytes.split(';'),strict=True),1):
            assert link.startswith('ftp.sra.ebi.ac.uk/vol1/fastq/') and link.endswith(row.run_accession+f'_{mate}.fastq.gz')
            url='https://'+link
            dest=SCRATCH/Path(link).name
            if not dest.exists():
                tmp=dest.with_suffix('.part')
                if dest.with_suffix('.prefetch').exists():
                    for _ in range(150):
                        if dest.exists() or 'exit ' in (HERE/'logs/prefetch.log').read_text().splitlines()[-2][:5]:break
                        time.sleep(10)
                if not dest.exists():
                    if dest.with_suffix('.prefetch').exists():dest.with_suffix('.prefetch').replace(tmp)
                    for attempt in range(6):
                        print('fetch',url,'offset',tmp.stat().st_size if tmp.exists() else 0)
                        ret=subprocess.run(['curl','--fail','--silent','--show-error','--location','--continue-at','-',
                                       '--connect-timeout','20','--max-time','450','--speed-time','60','--speed-limit','2000',
                                       '--output',tmp,url])
                        print('curl exit',ret.returncode)
                        if ret.returncode==0:break
                    assert tmp.stat().st_size==int(size)
                    with open(tmp,'rb') as f:assert hashlib.file_digest(f,'md5').hexdigest()==md5
                    tmp.replace(dest)
            assert dest.stat().st_size==int(size)
            with open(dest,'rb') as f:
                assert hashlib.file_digest(f,'md5').hexdigest()==md5
            with gzip.open(dest,'rt') as f:
                print(gsm,row.run_accession,mate,md5)
                for _ in range(4):print(next(f).strip())
            receipts.append(dict(gsm=gsm,run=row.run_accession,mate=mate,url=url,file=dest.name,md5=md5,
                                 sha256=hash_file(dest),size=size))
    write(pd.DataFrame(receipts),OUT/'raw_inputs.tsv')


if __name__=='__main__':main()
