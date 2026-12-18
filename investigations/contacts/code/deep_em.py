# investigations/contacts/code/deep_em.py
"""Extract 25 kb group-average non-CG tracks without implying new replicates."""
from common import *
from axis_table import ABCREF,overlaps
from atac_mask import margin
from raw_maps import chromsizes
from concurrent.futures import ThreadPoolExecutor
import pyBigWig,pysam,subprocess
import pyarrow as pa
pa.set_cpu_count(1);pa.set_io_thread_count(1)

FA=Path(os.getenv('REFFA',Path(os.environ['WORK'])/'reference_data/mm10.fa'))
FILES=[REPOS/'new/noncg-combined'/f'nonCG_{k}.bw' for k in ['ctrl','mut']]
DIM=CACHE/'deep'
DIM.mkdir(exist_ok=True)
SOURCES=ROOT.parent/'noncg/results'
METRICS=['CAC','other_CA','CC','CTC','other_CT','ambiguous']
GROUPS=['n','ctrl','mut','coord_n']
CHUNK=2500000

def label(s):
    # Index by the reference cytosine or the reference G on the opposite strand.
    # Because s is padded by two on either side, offsets align to the center.
    c=np.frombuffer(s.encode('ASCII'),dtype='S1')
    base=c[2:-2]
    plus=base==b'C'
    minus=base==b'G'
    a=c[3:-1];b=c[4:]; rev=c[1:-3]; back=c[:-4]
    ca=(plus&(a==b'A'))|(minus&(rev==b'T'))
    cc=(plus&(a==b'C'))|(minus&(rev==b'G'))
    ct=(plus&(a==b'T'))|(minus&(rev==b'A'))
    c3=(plus&(b==b'C'))|(minus&(back==b'G'))
    valid=((plus&(b!=b'N'))|(minus&(back!=b'N')))
    code=np.select([ca&c3,ca&valid,cc&valid,ct&c3,ct&valid],range(5),default=5).astype('i4')
    return code,(plus|minus)

def check(s,indices,code):
    for x in indices:
        if s[x+2]=='C': k=s[x+2:x+5]
        elif s[x+2]=='G': k=s[x:x+3].translate(str.maketrans('ACGT','TGCA'))[::-1]
        else: k='NNN'
        wanted=5
        if 'N' not in k:
            if k.startswith('CA'): wanted=0 if k=='CAC' else 1
            elif k.startswith('CC'): wanted=2
            elif k.startswith('CT'): wanted=3 if k=='CTC' else 4
        assert wanted==code[x],(k,x,code[x],wanted)

def process(c):
    n=chromsizes()[c]
    m=(n+24999)//25000
    t=pd.read_csv(ABCREF/'atac.tsv.gz',sep='\t')
    mask=margin(t[t.chrom==c])
    bw=[pyBigWig.open(str(f)) for f in FILES]
    assert all(h.chroms(c)==n for h in bw)
    out={'all':np.zeros((4,m,6)),'far':np.zeros((4,m,6))}
    gc=np.zeros(m)
    counts=np.zeros(4,dtype=np.int64)
    rng=np.random.default_rng(int(c[3:])*1887)
    with pysam.FastaFile(str(FA)) as fa:
        for lo in range(0,n,CHUNK):
            hi=min(n,lo+CHUNK)
            s=('N'*max(0,2-lo))+fa.fetch(c,max(0,lo-2),min(n,hi+2)).upper()+('N'*max(0,hi+2-n))
            assert len(s)==hi-lo+4
            x,y=[h.values(c,lo,hi,numpy=True) for h in bw]
            p=np.isfinite(x);q=np.isfinite(y);common=p&q
            code,base=label(s)
            counts+=[p.sum(),q.sum(),common.sum(),((code==5)&common).sum()]
            for a,ok in [(x,p),(y,q)]:
                assert np.all((a[ok]>=0)&(a[ok]<=1))
            idx=np.arange(lo,hi,dtype=np.int32)
            bin_id=idx//25000
            gc+=np.bincount(bin_id,weights=base,minlength=m)
            group=bin_id*6+code
            check(s,rng.choice(len(code),min(len(code),15),replace=False),code)
            sel=np.flatnonzero(common)
            if len(sel):
                picks=rng.choice(sel,min(3,len(sel)),replace=False)
                check(s,picks,code)
                for pos in picks:
                    for track,val in zip(bw,[x,y],strict=True):
                        z=track.intervals(c,int(lo+pos),int(lo+pos+1))
                        assert len(z)==1 and z[0][2]==val[pos]
            for mode,allowed in [('all',np.ones_like(common)),('far',~overlaps(idx,mask))]:
                used=allowed&common
                j=group[used]
                for k,weights in enumerate([None,x[used],y[used]]):
                    out[mode][k]+=np.bincount(j,weights=weights,minlength=m*6).reshape(m,6)
                out[mode][3]+=np.bincount(group[allowed],minlength=m*6).reshape(m,6)
    for track in bw: track.close()
    expected=pd.read_csv(SOURCES/'combined_qc.tsv',sep='\t').set_index('chr')
    np.testing.assert_equal(counts,expected.loc[c,['n_ctrl','n_mut','n_common','n_nonCH']].to_numpy())
    print(c,'matched',counts.tolist(),flush=True)
    records={'chrom':c,'start':np.arange(m)*25000,'gc_bp':gc}
    for mode,table in out.items():
        for j,label_ in enumerate(METRICS[:-1]):
            for i,name in enumerate(GROUPS):
                records[mode+'_'+label_+'_'+name]=table[i,:,j]
    pd.DataFrame(records).to_parquet(DIM/f'{c}.parquet',index=False)

def worker(c):
    subprocess.run([sys.executable,'-B','-u',__file__,c],check=True)

def main():
    info()
    with ThreadPoolExecutor(max_workers=3) as pool: list(pool.map(worker,AUTOS))
    file_index([*FILES,FA,ABCREF/'atac.tsv.gz',SOURCES/'combined_qc.tsv',SOURCES/'combined_inputs.tsv'],'deep_files.tsv')
if __name__=='__main__':
    if len(sys.argv)>1: process(sys.argv[1])
    else: main()
