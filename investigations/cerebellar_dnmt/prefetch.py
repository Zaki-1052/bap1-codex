# investigations/cerebellar_dnmt/prefetch.py
"""Optional concurrent download of the final two public runs during an ENA transfer stall."""
import hashlib
import subprocess
from study import *

def prefetch():
    md=read(OUT/'raw_metadata.tsv').sort_values('run_accession',ascending=False)
    for row in md.iloc[:2].itertuples():
        assert row.run_accession in ['SRR1930026','SRR1930027']
        for link,size,digest in zip(row.fastq_ftp.split(';'),row.fastq_bytes.split(';'),
                                   row.fastq_md5.split(';'),strict=True):
            assert link.startswith('ftp.sra.ebi.ac.uk/vol1/fastq/') and row.run_accession in link
            path=SCRATCH/Path(link).name
            part=path.with_suffix('.prefetch')
            if path.exists():continue
            if path.with_suffix('.part').exists():return
            for _ in range(4):
                print('https://'+link,part.stat().st_size if part.exists() else 0)
                r=subprocess.run(['curl','--fail','--location','--silent','--show-error','--continue-at','-',
                    '--connect-timeout','20','--max-time','450','--speed-time','60','--speed-limit','2000',
                    '--output',part,'https://'+link])
                print('curl exit',r.returncode)
                if r.returncode==0:break
                if path.exists() or path.with_suffix('.part').exists():return
            assert part.stat().st_size==int(size)
            with open(part,'rb') as f:assert hashlib.file_digest(f,'md5').hexdigest()==digest
            print(digest,'matched')
            if path.exists() or path.with_suffix('.part').exists():return
            part.replace(path)


if __name__=='__main__':prefetch()
