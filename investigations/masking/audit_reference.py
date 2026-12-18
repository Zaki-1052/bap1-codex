# investigations/masking/audit_reference.py
"""Compare the 66 reference contigs. Store a bit mask of bases readable in the historical lab FASTA."""
from common import *
import pysam,subprocess
from argparse import ArgumentParser

DIR=W/'reference_data/mm10_full'
TAB=Path(__file__).resolve().parent/'results'
KEEP=W/'retained/masking'
ALT=DIR/'mm10.fa'
LAB=Path(os.environ.get('LAB_MM10','/home/ubuntu/cutruntools/assemblies/chrom.mm10/mm10.fa'))
INSPECT=Path(os.environ['MARINER'])/'bin/bowtie2-inspect'


def full():
    rows=[]
    with pysam.FastaFile(str(LAB)) as historical,pysam.FastaFile(str(ALT)) as ref,pysam.FastaFile(str(FA)) as main:
        assert historical.references==ref.references and historical.lengths==ref.lengths
        for c in ref.references:
            h=historical.fetch(c).upper().encode()
            r=ref.fetch(c).upper().encode()
            if c in main.references:assert r==main.fetch(c).upper().encode()
            x=np.frombuffer(h,dtype='u1')
            y=np.frombuffer(r,dtype='u1')
            assert set(h)<=set(b'ACGTN') and set(r)<=set(b'ACGTN'),(c,set(h),set(r))
            keep=x!=78
            diff=(x!=y)
            new=int(diff.sum())
            bad=int(np.sum(diff&keep))
            assert bad==0,(c,new,bad)
            masked=int(len(x)-keep.sum())
            assert masked-new==r.count(b'N')
            line=dict(chrom=c,length=len(x),N_historical=masked,additional_N=new,masked_fraction=new/len(x),
                      N_full=masked-new,other_mismatch=bad,sha_masked=hashlib.sha256(h).hexdigest(),
                      sha_full=hashlib.sha256(r).hexdigest())
            if c in AUTO:
                with np.load(C/f'{c}.npz') as z:pos=z['pos']
                line.update(total_cg=len(pos),retained_cg=int(np.sum(keep[pos]&keep[pos+1])))
                np.save(KEEP/f'{c}.npy',np.packbits(keep))
                line['packed']=hash_file(KEEP/f'{c}.npy')
            print(c,new,round(new/len(x),4),bad,flush=True)
            rows.append(line)
            del h,r,x,y,keep,diff
    frame=pd.DataFrame(rows)
    write(frame,TAB/'sequence.tsv')
    for selection in [frame.chrom.isin(AUTO),frame.chrom.notna()]:
        u=frame[selection].sum(numeric_only=True)
        print(int(u.length),int(u.additional_N),float(u.additional_N/u.length),int(u.total_cg),int(u.retained_cg))
    hashes=[dict(file=str(f),bytes=f.stat().st_size,sha256=hash_file(f)) for f in (FA,ALT,LAB)]
    write(pd.DataFrame(hashes),TAB/'reference_checks.tsv')


def inspect():
    seq=read(TAB/'sequence.tsv').set_index('chrom')
    files=read(TAB/'index_files.tsv')
    for rec in files.itertuples():
        assert hash_file(DIR/rec.name)==rec.sha256
    cmd=[str(INSPECT),'-a','8192',str(DIR/'mm10')]
    print('inspect command',cmd,flush=True)
    current=None;seen=[]
    with subprocess.Popen(cmd,stdout=subprocess.PIPE) as proc:
        def record():
            if current is None:return
            h=digest.hexdigest()
            print(current,n,h==seq.loc[current,'sha_full'],flush=True)
            seen.append(dict(chrom=current,length=n,sha_index=h,expected=seq.loc[current,'sha_full'],
                             match=(h==seq.loc[current,'sha_full'] and n==seq.loc[current,'length'])))
        for line in proc.stdout:
            if line.startswith(b'>'):
                record()
                current=line[1:].decode().split()[0]
                digest=hashlib.sha256()
                n=0
            else:
                nucleotides=line.strip().upper()
                digest.update(nucleotides)
                n+=len(nucleotides)
        record()
        assert proc.wait()==0
    t=pd.DataFrame(seen)
    write(t,TAB/'unmasked_index.tsv')
    assert t.chrom.is_unique and set(t.chrom)==set(seq.index) and t.match.all()
    print('all 66 contigs agree')
    # The downloaded zip is reproducible, the six index files and all digests are retained.
    f=W/'scratch/masking/mm10.zip'
    if f.exists():
        assert hash_file(f)==files.archive_sha.unique().item()
        f.unlink()
        print('removed verified scratch archive',f)


if __name__=='__main__':
    p=ArgumentParser()
    p.add_argument('step',choices=['fasta','inspect'])
    if p.parse_args().step=='fasta':full()
    else:inspect()
