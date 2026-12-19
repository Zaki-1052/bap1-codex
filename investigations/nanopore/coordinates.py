# investigations/nanopore/coordinates.py
"""Exact mm10 ↔ mm39 mapping of CpG dyads and 8 bp context. See independent check in check_map.R."""
from collections import defaultdict
import gzip
import hashlib
import struct
import shutil
from time import monotonic
import pysam
from data import (np,pd,read,write,hash_file,verify,AUTO,R,FA,LENGTHS,DL,TAB,KEEP,TMP,grid,profiles)


class Reference:
    """Read UCSC 2bit v0 with N blocks and lower-case masks kept separately.

    Format specification: https://genome.ucsc.edu/FAQ/FAQformat.html#format7
    The genome enters calculations only after verification against the UCSC MD5.
    """

    def __init__(self,file):
        self.file=file
        with open(file,'rb') as f:
            header=f.read(16)
            self.order='<' if struct.unpack('<I',header[:4])[0]==0x1A412743 else '>'
            sig,version,n,reserved=struct.unpack(self.order+'4I',header)
            assert sig==0x1A412743 and version==reserved==0
            self.index={}
            for _ in range(n):
                name=f.read(f.read(1)[0]).decode('ascii')
                self.index[name]=self.integer(f)
            assert len(self.index)==n

    def integer(self,f):
        return struct.unpack(self.order+'I',f.read(4))[0]

    def intervals(self,f,length):
        n=self.integer(f)
        start,width=np.frombuffer(f.read(n*8),dtype=self.order+'u4').reshape(2,n).astype('i4')
        end=start+width
        assert np.all(width>0) and np.all(end<=length) and np.all(end[:-1]<=start[1:])
        return start,end

    def sequence(self,chrom):
        with open(self.file,'rb') as f:
            f.seek(self.index[chrom])
            length=self.integer(f)
            nblock=self.intervals(f,length)
            mask=self.intervals(f,length)
            assert self.integer(f)==0
            data=np.frombuffer(f.read((length+3)//4),dtype='u1')
        code=np.frombuffer(b'TCAG',dtype='u1')
        lookup=code[(np.arange(256,dtype='u1')[:,None] >> np.array([6,4,2,0],dtype='u1')) & 3]
        base=lookup[data].reshape(-1)[:length]
        for s,e in zip(*nblock):
            base[s:e]=ord('N')
        return base,mask


def read_chain(filename):
    """Read one chain table using its source as target in UCSC terminology."""
    path=verify(DL/filename,TAB/'downloads.tsv')
    with gzip.open(path,'rb') as src,open(TMP/path.stem,'wb') as out:
        shutil.copyfileobj(src,out)
    chunks=defaultdict(list)
    finished=True
    with open(TMP/path.stem) as handle:
        for line in handle:
            if not line.strip():continue
            if line.startswith('chain '):
                assert finished
                _,score,src,nsrc,dirsrc,s,send,dst,ndst,dirdst,d,dend,i=line.split()
                assert dirsrc=='+' and dirdst in ['+','-']
                s,send,d,dend,nsrc,ndst=map(int,[s,send,d,dend,nsrc,ndst])
                assert 0<=s<send<=nsrc and 0<=d<dend<=ndst
                finished=False
            else:
                fields=[int(x) for x in line.split()]
                assert len(fields) in [1,3] and not finished
                k=fields[0]
                assert k>0
                step=1 if dirdst=='+' else -1
                first=d if step==1 else ndst-1-d
                if src in AUTO: chunks[src].append((s,s+k,first,step,dst==src,nsrc,ndst))
                s+=k
                d+=k
                if len(fields)==1:
                    assert s==send and d==dend
                    finished=True
                else:
                    s+=fields[1]
                    d+=fields[2]
    assert finished and set(chunks)==set(AUTO)
    return {c:np.array(sorted(v),dtype='i4') for c,v in chunks.items()}


def transform(blocks,positions,src_len,dst_len):
    """Find complete 8-mer mappings to the homologous chromosome. Return forward-C positions."""
    s,e,first,step,same,length,outsize=blocks.T
    assert np.all(s[1:]>=e[:-1]) and np.all(length==src_len) and np.all(outsize[same==1]==dst_len)
    # x is the source plus-strand C. The covered interval is [x−3, x+5).
    row=np.searchsorted(s,positions-3,side='right')-1
    ok=(row>=0)&(e[row]>=positions+5)&(same[row]==1)
    strand=step[row].astype('i1')
    # If inverted, the mapped source C is the G at the target and the next source base is its C.
    dst=first[row]+strand*(positions-s[row])-(strand<0)
    assert np.all((dst[ok]>=3)&(dst[ok]+4<dst_len))
    dst[~ok]=-1
    strand[~ok]=0
    return dst,strand


def masked(mask,start,end):
    left,right=mask
    return np.searchsorted(left,end,side='left')>np.searchsorted(right,start,side='right')


def ref_cg(chrom,base,mask):
    """Save only reference dyad positions and the two soft-mask bits for the independent bed check."""
    cg=np.flatnonzero((base[:-1]==ord('C'))&(base[1:]==ord('G'))).astype('i4')
    bits=masked(mask,cg,cg+1).astype('u1')+2*masked(mask,cg+1,cg+2).astype('u1')
    file=TMP/'reference'/f'{chrom}.npz'
    np.savez_compressed(file,cg=cg,bits=bits)
    n=np.bincount(bits,minlength=4)
    return dict(chrom=chrom,length=len(base),cg=len(cg),visible=n[0],mask_C=n[1],mask_G=n[2],mask_both=n[3],
                mask_bases=np.sum(mask[1]-mask[0]),sha256=hash_file(file),bytes=file.stat().st_size)


def context(base,positions):
    assert np.all((positions>=3)&(positions+4<len(base)))
    # Arrange in columns so that one byte string can be compared per site.
    return np.column_stack([base[positions+k] for k in range(-3,5)]).copy(order='C').view('S8').ravel()


def align(chrom,base,mask,forward,reverse,words,complement):
    pos,code,_,_=grid(chrom)
    assert np.all(np.diff(pos)>0)
    dst,step=transform(forward,pos,LENGTHS[chrom],len(base))
    back,orientation=transform(reverse,dst,len(base),LENGTHS[chrom])
    reciprocal=(step!=0)&(orientation==step)&(back==pos)
    refcheck=read(R/'investigations/masking/results/sequence.tsv').set_index('chrom').loc[chrom]
    with pysam.FastaFile(str(FA)) as ref:
        seq=ref.fetch(chrom).upper().encode('ascii')
    assert hashlib.sha256(seq).hexdigest()==refcheck.sha_full
    assert np.all((np.frombuffer(seq,'u1')[pos]==ord('C'))&(np.frombuffer(seq,'u1')[pos+1]==ord('G')))
    usable=code>=0
    np.testing.assert_array_equal(context(np.frombuffer(seq,'u1'),pos[usable]),words[code[usable]])
    del seq
    idx=np.flatnonzero(reciprocal&usable)
    seq_match=np.zeros(len(pos),bool)
    raw=context(base,dst[idx])
    oriented=np.where(step[idx]==1,code[idx],complement[code[idx]])
    seq_match[idx]=raw==words[oriented]
    assert np.unique(dst[seq_match]).size==seq_match.sum()
    v=seq_match&~masked(mask,dst,dst+2)
    vf=seq_match&~masked(mask,dst-3,dst+5)
    assert np.all(~vf|v)
    n_fwd=(step!=0).sum()
    dst[~seq_match]=-1
    step[~seq_match]=0
    out=KEEP/'map'/f'{chrom}.npz'
    np.savez_compressed(out,pos10=pos,pos39=dst,strand=step,visible=v,full_visible=vf)
    with np.load(out) as f:
        for key,field in zip(('pos10','pos39','strand','visible','full_visible'),(pos,dst,step,v,vf)):
            np.testing.assert_array_equal(f[key],field)
    info=dict(chrom=chrom,n_grid=len(pos),forward=n_fwd,reciprocal=reciprocal.sum(),
              unambiguous=(reciprocal&usable).sum(),exact=seq_match.sum(),reverse=(step<0).sum(),
              visible=v.sum(),full_visible=vf.sum(),bytes=out.stat().st_size,sha256=hash_file(out))
    # Send every inversion and probes adjacent to each chain boundary to a separate implementation.
    rng=np.random.default_rng(287514+int(chrom[3:]))
    edge=np.searchsorted(pos,forward[:,:2].ravel())
    eligible=np.flatnonzero(seq_match)
    ix=np.unique(np.r_[rng.choice(eligible,size=2000,replace=False),np.flatnonzero(step<0),
                       (edge-1).clip(0,len(pos)-1),edge.clip(0,len(pos)-1)])
    use=ix[seq_match[ix]]
    check=pd.DataFrame(dict(chrom=chrom,pos10=pos[use],pos39=dst[use],step=step[use],
                            word=words[code[use]].astype(str),visible=v[use]))
    return info,check


def main():
    (KEEP/'map').mkdir(exist_ok=True)
    (TMP/'reference').mkdir(exist_ok=True)
    ref=Reference(verify(DL/'mm39.2bit',TAB/'downloads.tsv'))
    fwd=read_chain('mm10ToMm39.over.chain.gz')
    rev=read_chain('mm39ToMm10.over.chain.gz')
    words,compl,_,_=profiles()
    words=words.astype('S8')
    checks=[]
    mapping=[]
    records=[]
    for chrom in sorted(ref.index,key=lambda c:c not in AUTO):
        start=monotonic()
        base,mask=ref.sequence(chrom)
        record=ref_cg(chrom,base,mask)
        records.append(record)
        if chrom in AUTO:
            info,check=align(chrom,base,mask,fwd[chrom],rev[chrom],words,compl)
            mapping.append(info)
            checks.append(check)
            print(info,round(monotonic()-start,2),flush=True)
        del base
    data=pd.DataFrame(mapping)
    assert data.n_grid.sum()==18698728
    print('all autosomal sites',data.sum(numeric_only=True))
    write(data,TAB/'mapping.tsv')
    write(pd.DataFrame(records),TAB/'mm39.tsv')
    write(pd.concat(checks),TAB/'mapping_check.tsv.gz')


if __name__=='__main__':
    main()
