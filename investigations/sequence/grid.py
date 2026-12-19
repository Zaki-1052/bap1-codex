# investigations/sequence/grid.py
"""Index the two flanks and a shifted control at every dyad on the common 16-pool grid."""
import sys
from time import monotonic
import pysam
from common import *
import preferences as pref
from sources import KEEP,TAB
sys.path.insert(0,str(R/'investigations/acquisition'))
import tiles

OFFSET=np.array([-3,-2,-1,2,3,4])
CODE=np.full(256,-1,'i2')
CODE[np.frombuffer(b'ACGT',dtype='u1')]=np.arange(4)
MISS=-1
SHIFT=21


def motifs(seq,pos,words,check=160):
    """Lexical index into the 4096 NNNCGNNN sequences. Mark ambiguous or incomplete flanks."""
    base=np.frombuffer(seq,dtype='u1')
    good=(pos>=3)&(pos+4<len(base))
    use=np.flatnonzero(good)
    code=np.zeros(len(pos),dtype='i2')
    for offset in OFFSET:
        nt=CODE[base[pos[use]+offset]]
        code[use]=4*code[use]+np.maximum(nt,0)
        good[use[nt<0]]=False
    code[~good]=MISS
    rng=np.random.default_rng(3892)
    chosen=np.unique(np.r_[0,len(pos)-1,rng.integers(len(pos),size=min(check,len(pos))),np.flatnonzero(~good)[:100]])
    for ix in chosen:
        p=int(pos[ix])
        s=(seq[p-3:p]+b'CG'+seq[p+2:p+5]).decode() if 3<=p and p+4<len(base) else ''
        if len(s)!=8 or set(s)-set('ACGT'):
            assert code[ix]==MISS
        else:
            assert code[ix]>=0 and words[code[ix]]==s
    return code


def extract(c,pos,words):
    with pysam.FastaFile(str(FA)) as f:seq=f.fetch(c).upper().encode()
    record=read(tiles.MASK/'sequence.tsv').set_index('chrom').loc[c]
    assert hashlib.sha256(seq).hexdigest()==record.sha_full
    base=np.frombuffer(seq,dtype='u1')
    assert np.all((base[pos]==ord('C'))&(base[pos+1]==ord('G')))
    codes=motifs(seq,pos,words)
    shifted=motifs(seq,pos+SHIFT,words)
    valid=(pos+SHIFT+1<len(base))
    same=np.zeros(len(pos),bool)
    same[valid]=(base[pos[valid]+SHIFT]==ord('C'))&(base[pos[valid]+1+SHIFT]==ord('G'))
    return codes,shifted,same


def get(c,verify=True):
    f=KEEP/(c+'.npz')
    if verify:
        row=read(TAB/'grid.tsv').set_index('chrom').loc[c]
        assert hash_file(f)==row.sha256
    with np.load(f) as z:
        return z['pos'],z['codes'],z['shifted'],z['cg_at_shift']


def main():
    words,comp,profiles,risk=pref.load()
    progress=[]
    for c in AUTO:
        time=monotonic()
        source=read(tiles.TAB/'tiles.tsv').set_index('chrom').loc[c]
        assert hash_file(C/f'{c}.npz')==source.grid
        for stage in ['P12','adult']:
            assert hash_file(tiles.COUNT_PATH/stage/(c+'.npz'))==source[stage.lower()]
        ref,pos,_,depth=tiles.raw(c)
        code,shift,same=extract(c,pos,words)
        k=tiles.load(c,['start','n','clean','wide'],True)
        rid=k.start.searchsorted((pos//500)*500)
        np.testing.assert_array_equal(k.start.to_numpy()[rid],500*(pos//500))
        mask=(k.clean&(k.n>=5)).to_numpy()[rid]
        assert mask.sum()==source.n_primary
        valid=mask&(code>=0)
        info=dict(chrom=c,total=len(code),ambiguous=(code<0).sum(),primary=mask.sum(),
                  primary_unavailable=(mask&(code<0)).sum(),shift_unavailable=(mask&(shift<0)).sum(),
                  palindromic=(code[valid]==comp[code[valid]]).sum(),limited=risk[code[valid]].sum(),
                  extra_CG=np.sum(profiles[0,code[valid],-1]>0),observed_contexts=np.unique(code[valid]).size,
                  primary_5depth=np.sum(valid&(depth.min(1)>=5)))
        path=KEEP/f'{c}.npz'
        np.savez_compressed(path,pos=pos,codes=code,shifted=shift,cg_at_shift=same)
        for x,y in zip(get(c,False),[pos,code,shift,same]):np.testing.assert_array_equal(x,y)
        print(info,round(monotonic()-time,2),flush=True)
        progress.append(dict(**info,bytes=path.stat().st_size,sha256=hash_file(path)))
    s=pd.DataFrame(progress)
    print(s.sum(numeric_only=True))
    assert s.total.sum()==18698728
    write(s,TAB/'grid.tsv')


if __name__=='__main__':main()
