# investigations/polycomb/code/conway_test.py
"""Verify one complete archive selection against both independent ENA mate files."""
from conway_reads import *
import pysam

def check(r):
    dest=directory(r)
    fq,reference=selected(r,record=True)
    checks=[]
    choices=np.zeros(r.read_count+1,bool)
    for _,a,b in reference['ranges']:choices[a:b+1]=True
    assert choices.sum()==READS
    for i,(url,size,md5,expected) in enumerate(zip(r.fastq_ftp.split(';'),r.fastq_bytes.split(';'),
                  r.fastq_md5.split(';'),reference['selected'],strict=True),1):
        path=dest/f'ena{i}.fq.gz'
        assert url.startswith('ftp.sra.ebi.ac.uk/vol1/fastq/') and url.endswith(r.run_accession+f'_{i}.fastq.gz')
        cmd=['curl','--fail','--silent','--show-error','--location','--continue-at','-','--connect-timeout','25',
             '--retry','3','--max-time','500','--output',path,'https://'+url]
        for j in range(4):
            if path.exists() and path.stat().st_size==int(size):break
            code=subprocess.run(cmdline(cmd)).returncode
            if code==0:break
            if code not in [18,28,56] or j==3:raise subprocess.CalledProcessError(code,cmd)
        with path.open('rb') as h:actual=hashlib.file_digest(h,'md5').hexdigest()
        assert path.stat().st_size==int(size) and actual==md5
        log('verified',r.run_accession,i,actual)
        sha=hashlib.sha256()
        n=0
        with pysam.FastxFile(str(path),persist=False) as src:
            for j,item in enumerate(src,1):
                if not choices[j]:continue
                assert item.name.removesuffix('/'+str(i))==f'{r.run_accession}.{j}',item.name
                assert len(item.sequence)==len(item.quality)>0
                sha.update(f'@{j}/{i}\n{item.sequence}\n+\n{item.quality}\n'.encode())
                n+=1
        assert j==r.read_count and n==READS
        log('selected',r.run_accession,i,sha.hexdigest(),expected)
        assert sha.hexdigest()==expected
        checks.append(dict(accession=r.run_accession,mate=i,selected=n,total=j,md5=md5,sha=sha.hexdigest()))
        path.unlink()
    write(pd.DataFrame(checks),TAB/'conway_selection_check.tsv')
    for t in fq:t.unlink()
if __name__=='__main__':check(next(SAMPLES.itertuples(index=False)))
