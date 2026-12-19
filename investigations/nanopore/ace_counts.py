# investigations/nanopore/ace_counts.py
"""Map deposited ACE nonconversion counts to the same mm10 dyad and strand coordinates."""
from time import monotonic
import argparse
import hashlib
from data import (np,pd,read,write,hash_file,verify,AUTO,TAB,W,R,DL,KEEP,SEQ,grid)
from fetch import disk
from fetch_ace import EXPECTED

RING=R/'investigations/ring_dna/results'
G9=W/'retained/ring_dna'
ACE=list(EXPECTED)
FIELDS=['nonconverted','coverage']


def alignment(c,mm9):
    # Use the existing reciprocal rtracklayer map and exact eight-base match filter.
    # Adopt an explicit strand flip for inversions. Reverify interval uniqueness and both grid checksums.
    align=G9/f'{c}_align.tsv.gz'
    row=read(RING/'reciprocal_lift.tsv').set_index('chr').loc[c]
    with align.open('rb') as f:assert hashlib.file_digest(f,'md5').hexdigest()==row.md5
    tab=read(align)
    assert len(tab)==row.reciprocal and tab.mm9.is_unique and tab.mm10.is_unique
    assert set(tab.strand)<=set('+-') and tab.mm10.is_monotonic_increasing
    pos,_,_,_=grid(c)
    path=verify(W/'retained/sequence'/f'{c}_good9.npy',SEQ/'cross_assembly.tsv','chrom',value=c)
    flag=np.unpackbits(np.load(path),count=len(pos)).astype(bool)
    ref=read(SEQ/'cross_assembly.tsv').set_index('chrom').loc[c]
    assert flag.sum()==ref.match and len(pos)==ref.n
    use=np.flatnonzero(flag)
    lookup=np.searchsorted(tab.mm10.to_numpy(),pos[use])
    np.testing.assert_array_equal(tab.mm10.to_numpy()[lookup],pos[use])
    p9=tab.mm9.to_numpy()[lookup]
    rev=tab.strand.to_numpy()[lookup]=='-'
    ix=np.searchsorted(mm9,p9)
    np.testing.assert_array_equal(mm9[ix],p9)
    assert rev.sum()==ref.reverse_match
    return len(pos),use,ix,rev


def process(c,rows,k):
    start=monotonic()
    geno=verify(G9/f'{c}_mm9.npy',RING/'mm9_sites.tsv','chrom','digest',c)
    ref=np.load(geno)
    assert rows.shape==(len(ref)*2,6),(c,rows.shape,len(ref))
    assert np.all(rows.chr.values==c)
    assert (rows.end-rows.start).eq(1).all()
    assert rows.strand.iloc[::2].eq('+').all() and rows.strand.iloc[1::2].eq('-').all()
    np.testing.assert_array_equal(rows.start.values[::2],ref)
    np.testing.assert_array_equal(rows.start.values[1::2],ref+1)
    # Submitted frequencies have six significant digits. Check unique count recovery at every site.
    freq=rows.freqC.to_numpy()
    coverage=rows.coverage.to_numpy()
    assert np.isfinite(freq).all() and np.all((freq>=0)&(freq<=1)) and coverage.min()>=0
    assert np.all(freq[coverage==0]==0)
    error=np.abs(freq*coverage-np.rint(freq*coverage))
    maxdiff=error.max()
    assert coverage.max()<65536 and np.all(error<=.00000051*coverage+1.e-9) and maxdiff<.5,(c,maxdiff,coverage.max())
    call=np.rint(freq*coverage).astype('u2')
    all_counts=np.stack([call,coverage.astype('u2')],axis=1).reshape(len(ref),2,2)
    n,use,index,reverse=alignment(c,ref)
    aligned=np.zeros((n,2,2),dtype='u2')
    z=all_counts[index]
    z[reverse]=z[reverse,::-1]
    aligned[use]=z
    assert np.all(aligned[:,:,0]<=aligned[:,:,1])
    target=KEEP/'ace'/k/f'{c}.npz'
    disk(5*2**30+20*2**20)
    np.savez_compressed(target,counts=aligned,fields=FIELDS,source=k)
    with np.load(target) as f:np.testing.assert_array_equal(aligned,f['counts'])
    result=dict(chrom=c,mm9=len(ref),covered=int((coverage>0).sum()),depth=coverage.sum(),C=call.sum(),
                max_depth=coverage.max(),rounding_error=maxdiff,exact=len(use),reverse=reverse.sum(),
                paired=(aligned[:,:,1].min(1)>0).sum(),paired5=(aligned[:,:,1].min(1)>=5).sum(),
                bytes=target.stat().st_size,sha256=hash_file(target))
    print(k,c,result,round(monotonic()-start,1),flush=True)
    return result


def run(k):
    fname=f'GSE116016_ACE-Seq_{k}.mm9_CG.txt.gz'
    path=verify(DL/fname,TAB/'ace_sources.tsv')
    print(k,path,flush=True)
    (KEEP/'ace'/k).mkdir(exist_ok=True,parents=True)
    schema={'chr':str,'start':'i4','end':'i4','freqC':'f8','coverage':'i4','strand':str}
    previous=None
    seen=[]
    rows=[]
    records=[]
    with pd.read_table(path,dtype=schema,chunksize=400000) as chunks:
        for chunk in chunks:
            assert list(chunk.columns)==list(schema)
            # Preserve original order within each chromosome to validate against the complete reference.
            codes,labels=pd.factorize(chunk.chr,sort=False)
            assert np.min(np.diff(codes))>=0
            for c,part in chunk.groupby('chr',sort=False):
                if c!=previous:
                    if previous in AUTO:records.append(process(previous,pd.concat(rows,ignore_index=True),k))
                    rows=[]
                    assert c not in seen
                    previous=c
                    seen.append(c)
                if c in AUTO:rows.append(part)
    if previous in AUTO:records.append(process(previous,pd.concat(rows,ignore_index=True),k))
    assert set(AUTO)=={row['chrom'] for row in records}
    out=pd.DataFrame(records)
    write(out,TAB/f'ace_{k}.tsv')
    print(k,'totals',out.sum(numeric_only=True),flush=True)


def load(c,k):
    path=verify(KEEP/'ace'/k/f'{c}.npz',TAB/f'ace_{k}.tsv','chrom',value=c)
    with np.load(path) as f:
        assert f['fields'].tolist()==FIELDS and str(f['source'])==k
        return f['counts']


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('mode',choices=['all',*ACE])
    mode=p.parse_args().mode
    for k in ACE if mode=='all' else [mode]:run(k)
