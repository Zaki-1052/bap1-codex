# investigations/tet_reference/code/decoder_match.py
"""Compare two NCBI decoders on the same local, unaligned archive."""
from public_sra import TMP,manifest
import hashlib,os,subprocess,sys,time
N=25000
conda=['/home/ubuntu/miniconda3/bin/conda','run','--no-capture-output','--prefix','/home/ubuntu/miniconda3/envs/te_analysis']
def verify(run):
    os.environ.update(TMPDIR=str(TMP),HOME=str(TMP),NCBI_SETTINGS=str(TMP/'ncbi_settings'))
    archive=TMP/(run+'.sra')
    row=manifest().loc[run]
    for first in [1,int(row.spots)-N+1]:
        last=first+N-1
        result=[]
        for mode in ['vdb','fastq']:
            if mode=='vdb':
                args=['vdb-dump',str(archive),'-R',f'{first}-{last}','-T','SEQUENCE','-f','tab','-I','-C','READ,(INSDC:quality:text:phred_33)QUALITY','--output-buffer-size','8388608','--disable-multithreading']
            else:
                args=['fastq-dump','--split-spot','--skip-technical','--stdout','--readids','--minSpotId',str(first),'--maxSpotId',str(last),str(archive)]
            print(time.ctime(),mode,args,flush=True)
            d=iter(subprocess.check_output(conda+args,cwd=TMP).splitlines())
            digest=hashlib.sha256()
            for i in range(first,last+1):
                if mode=='vdb':
                    ident,s,q=next(d).split(b'\t')
                    assert int(ident)==i
                else:
                    sr=[];qr=[]
                    for r in [1,2]:
                        h,b,p,y=[next(d) for _ in range(4)]
                        assert h.split()[0]==f'@{run}.{i}.{r}'.encode() and p.startswith(b'+')
                        assert len(b)==len(y)==int(row.cycles)
                        sr.append(b);qr.append(y)
                    s=b''.join(sr);q=b''.join(qr)
                assert len(s)==len(q)==int(row.cycles)*2
                digest.update(s+q)
            assert not list(d)
            result.append(digest.hexdigest())
        print(first,last,result,flush=True)
        assert result[0]==result[1]
if __name__=='__main__': verify(sys.argv[1])
