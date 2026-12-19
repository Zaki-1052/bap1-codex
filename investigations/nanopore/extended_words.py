# investigations/nanopore/extended_words.py
"""Check the four additional reference bases used in 10- and 12-base sequence matches."""
import hashlib
import pysam
from data import np,pd,AUTO,TMP,TAB,FA,DL,R,write,read,hash_file,verify,get_map,profiles
from coordinates import Reference,masked
import tails

FILE=TMP/'outer.npz'
CODE=np.full(256,-1,dtype='i4')
CODE[np.frombuffer(b'ACGT',dtype='u1')]=np.arange(4)


def main():
    d=tails.get()
    words,_,_,_=profiles()
    reference=Reference(verify(DL/'mm39.2bit',TAB/'downloads.tsv'))
    records=[]
    w10=np.full(len(d['words']),-1,dtype='i4')
    w12=w10.copy()
    visible=np.zeros(len(w10),bool)
    for i,c in enumerate(AUTO,1):
        base39,mask=reference.sequence(c)
        with pysam.FastaFile(str(FA)) as f:seq=f.fetch(c).upper().encode()
        ref=read(R/'investigations/masking/results/sequence.tsv').set_index('chrom').loc[c]
        assert hashlib.sha256(seq).hexdigest()==ref.sha_full
        base10=np.frombuffer(seq,dtype='u1')
        pos10,pos39,steps,vis,_=get_map(c)
        use=np.flatnonzero(d['chrom']==i)
        p=d['pos'][use]
        ids=np.searchsorted(pos10,p)
        np.testing.assert_array_equal(pos10[ids],p)
        assert vis[ids].all()
        q=pos39[ids]
        rev=steps[ids]<0
        assert np.all((p>=5)&(p+6<len(base10))&(q>=5)&(q+6<len(base39)))
        exact=np.ones(len(use),bool)
        word=d['words'][use].astype('i4')
        # A CG at coordinate p includes bases p and p+1. The next flanks are (p-4,p+5) and (p-5,p+6).
        for depth in [4,5]:
            outer=[]
            for offset in [-depth,1+depth]:
                nt10=CODE[base10[p+offset]]
                nt39=CODE[base39[q+np.where(rev,1-offset,offset)]]
                nt39[rev]=3-nt39[rev]
                exact&=(nt10>=0)&(nt10==nt39)
                outer.append(nt10)
            word=word+4**(2*(depth-1))*(4*outer[0]+outer[1])
            dest=w10 if depth==4 else w12
            dest[use[exact]]=word[exact]
            assert np.max(word[exact])<4**(2*depth)
            np.testing.assert_array_equal(word[exact]%4096,d['words'][use[exact]])
        visible[use]=exact&~masked(mask,q-5,q+7)
        for j in np.flatnonzero(exact)[::257]:
            u=seq[p[j]-5:p[j]+7].decode()
            v=base39[q[j]-5:q[j]+7].tobytes().decode()
            if rev[j]:v=v[::-1].translate(str.maketrans('ACGT','TGCA'))
            assert u==v and u[2:10]==words[word[j]%4096]
            digits=[u[k] for k in [0,11,1,10,2,3,4,7,8,9]]
            encoded=sum('ACGT'.index(b)*4**(9-h) for h,b in enumerate(digits))
            assert encoded==word[j]
        rec=dict(chrom=c,sites=len(use),inversions=rev.sum(),exact10=np.sum(w10[use]>=0),
                 exact12=exact.sum(),unmasked12=visible[use].sum())
        records.append(rec)
        print(rec,flush=True)
        del base10,base39,seq
    np.savez_compressed(FILE,w10=w10,w12=w12,unmasked=visible)
    write(pd.DataFrame(records),TAB/'extended.tsv')
    write(pd.DataFrame([dict(name=FILE.name,bytes=FILE.stat().st_size,sha256=hash_file(FILE))]),TAB/'extended_file.tsv')


def load(d):
    with np.load(verify(FILE,TAB/'extended_file.tsv')) as f:
        assert len(f['w10'])==len(d['chrom'])
        for width in ['w10','w12']:
            v=f[width]
            np.testing.assert_array_equal(v[v>=0]%4096,d['words'][v>=0])
        return {8:d['words'].astype('i4'),10:f['w10'],12:f['w12']}


if __name__=='__main__':main()
