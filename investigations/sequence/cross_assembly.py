# investigations/sequence/cross_assembly.py
"""For comparisons to mm9 require that all eight DNA bases agree after reciprocal transfer."""
from grid import *
import tarfile
RD=R/'investigations/ring_dna/results'
GR=W/'retained/ring_dna'


def check(c,seq,words,reverse):
    ag=read(RD/'reciprocal_lift.tsv').set_index('chr').loc[c]
    f=GR/(c+'_align.tsv.gz')
    with f.open('rb') as stream:assert hashlib.file_digest(stream,'md5').hexdigest()==ag.md5
    references=read(RD/'mm9_sites.tsv').set_index('chrom').loc[c]
    assert len(seq)==references.length
    a=read(f)
    assert len(a)==ag.reciprocal and a.mm10.is_monotonic_increasing and set(a.strand)<=set('+-')
    pos,codes,_,_=get(c)
    target=np.searchsorted(pos,a.mm10)
    keep=(target<len(pos))&(pos[np.minimum(target,len(pos)-1)]==a.mm10.values)
    ix=target[keep]
    y=a.mm9.to_numpy()[keep]
    dna=np.frombuffer(seq,dtype='u1')
    is_cg=(dna[y]==ord('C'))&(dna[y+1]==ord('G'))
    flip=(a.strand.values[keep]=='-')
    z=motifs(seq,y,words)
    z[flip&(z>=0)]=reverse[z[flip&(z>=0)]]
    valid=is_cg&(z>=0)&(codes[ix]>=0)
    flag=np.zeros(len(pos),bool)
    flag[ix]=valid&(z==codes[ix])
    out=KEEP/f'{c}_good9.npy'
    np.save(out,np.packbits(flag))
    return dict(chrom=c,n=len(pos),paired=keep.sum(),known_dyad=is_cg.sum(),flanks_available=valid.sum(),
                match=int(flag.sum()),changed=int(valid.sum()-flag.sum()),reverse_match=flag[ix][flip].sum(),
                sha256=hash_file(out))


def matches(c):
    qc=read(TAB/'cross_assembly.tsv').set_index('chrom').loc[c]
    file=KEEP/f'{c}_good9.npy'
    assert hash_file(file)==qc.sha256
    a=np.unpackbits(np.load(file),count=qc.n).astype(bool)
    assert a.sum()==qc.match
    return a


def main():
    words,reverse,_,_=pref.load()
    archive=read(RD/'mm9_checks.tsv')
    src=W/'downloads/ring_dna/geo'/archive.file.item()
    assert hash_file(src)==archive.sha256.item()
    info=[]
    with tarfile.open(src,'r|gz') as stream:
        for p in stream:
            c=Path(p.name).stem
            if c not in AUTO:continue
            with stream.extractfile(p) as h:
                assert h.readline().decode().split()[0]=='>'+c
                b=h.read().upper().replace(b'\n',b'')
            info.append(check(c,b,words,reverse));del b
            print(info[-1],flush=True)
    assert sorted(row['chrom'] for row in info)==sorted(AUTO)
    df=pd.DataFrame(info)
    write(df,TAB/'cross_assembly.tsv')
    print(df.sum(numeric_only=True))
    for c in AUTO:matches(c)


if __name__=='__main__':main()
