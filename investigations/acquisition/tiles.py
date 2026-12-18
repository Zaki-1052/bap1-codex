# investigations/acquisition/tiles.py
"""Divide all observable CpG dyads into disjoint mm10 intervals independently of any peak."""
import sys
from time import monotonic
from itertools import product
import pysam
from common import *
sys.path.insert(0,str(R/'investigations/assay_model'))
from pilot import count_matrix

BASE=Path(__file__).resolve().parent
TAB=BASE/'results'
KEEP=W/'retained/acquisition'
VAL=W/'retained/valleys'
MASK=R/'investigations/masking/results'
GAP=L/'workdir/Func_annotation_v2/mm10_gaps.bed'
N=500
BIO=qc_samples()
assert BIO.stage.tolist()==['P12']*8+['adult']*8
assert BIO.condition.tolist()==(['control']*4+['mutant']*4)*2
assert BIO.sex.tolist()==(['female']*2+['male']*2)*4
assert BIO.batch.tolist()==[3]*8+[1,2]*4
METRICS=['mc','hmc','total']
KEYS=[f'{k}{j}' for j in range(16) for k in METRICS]
FOLDS=list(product([1,2],[1,2]))
SOURCES=['P12_1','P12_2','adult_1','adult_2']
MARKS=['ring','ub','atac','ac','me3']
STATES=['neither','early','adult','both','mixed']
COUNT_PATH=W/'retained/quant'
LOCATION='tiles'


def raw(c):
    """The existing common grid, with all percentages recalculated from integer counts."""
    with np.load(C/f'{c}.npz') as z:
        ref=z['pos']
        assert list(z['sample_id'])==list(BIO.sample_id)
        valid=z['rates'].min(axis=(1,2))>=0
    source=[]
    for a in ['P12','adult']:
        loc,y=count_matrix(a,c)
        np.testing.assert_array_equal(loc,ref)
        source.append(y[:,:,:4].astype('i4'))
    data=np.concatenate(source,axis=1)
    den=data[:,:,2]+data[:,:,3]
    valid&=np.all(den>0,axis=1)
    assert (data[:,:,:2].sum(2)<=data[:,:,2]).all() and np.min(data)>=0
    expected=read(R/'investigations/ring_dna/results/joint_support.tsv').query('chrom==@c')
    assert expected.lab.item()==valid.sum()
    return ref,ref[valid],data[valid],den[valid]


def low_membership(v,c,cut,pos):
    flags=[]
    for name in SOURCES:
        t=v[v.source.eq(name)&v.cut.eq(cut)&v.chrom.eq(c)]
        y=t.loc[t.eligible]
        assert len(y)>0 and np.all(y.start.to_numpy()[1:]>=y.end.to_numpy()[:-1])
        mask=overlaps(pos,pos+1,y.start,y.end)
        # Check the complete count of measured positions inside all non-overlapping segments.
        assert mask.sum()==np.sum(pos.searchsorted(y.end)-pos.searchsorted(y.start))
        flags.append(mask)
    return flags


def sequence(c,ref,pos,tiles,first):
    rec=read(MASK/'sequence.tsv').set_index('chrom').loc[c]
    path=W/'retained/masking'/f'{c}.npy'
    assert hash_file(path)==rec.packed
    m=np.unpackbits(np.load(path),count=LENGTHS[c])
    n=LENGTHS[c]//N
    assert len(m)==LENGTHS[c]
    hidden=np.add.reduceat((m[pos]&m[pos+1])==0,first,dtype='i4')
    indexes=tiles.start.to_numpy()//N
    tiles['masked_cg']=hidden
    tiles['visible']=m[:n*N].reshape(n,N).sum(axis=1,dtype='i4')[indexes]
    with pysam.FastaFile(str(FA)) as db:
        seq=db.fetch(c).upper().encode()
        assert hashlib.sha256(seq).hexdigest()==rec.sha_full
        bases=np.frombuffer(seq,dtype='u1')[:n*N].reshape(n,N)
        tiles['gc']=np.sum((bases==ord('C'))|(bases==ord('G')),axis=1,dtype='i4')[indexes]
        tiles['nN']=(bases==ord('N')).sum(axis=1,dtype='i4')[indexes]
    tiles['nref']=ref.searchsorted(tiles.end)-ref.searchsorted(tiles.start)
    assert np.all(tiles.nref>=tiles.n)


def intervals(c,tiles,peaks,exclusion):
    a=tiles.start.to_numpy()
    b=a+N
    for name,y in exclusion.items():
        v=y[y.chrom==c]
        tiles[name]=overlaps(a,b,v.start,v.end)
        tiles[name+'_wide']=overlaps(a-1750,b+1750,v.start,v.end)
    tiles['clean']=~tiles[list(exclusion)].any(axis=1)&(tiles.nN==0)
    tiles['wide']=~tiles[[k+'_wide' for k in exclusion]].any(axis=1)&tiles.clean&(a>=1750)&(b+1750<=LENGTHS[c])
    for mk,y in peaks.items():
        v=y[(y.chrom==c)&y.clean]
        any_peak=overlaps(a,b,v.start,v.end)
        seen=np.zeros(len(a),bool)
        tiles[mk+'_tested']=any_peak
        for direction in ['gain','loss','other']:
            s=v.loc[v.direction==direction]
            flag=overlaps(a,b,s.start,s.end)
            seen|=flag
            if direction!='other':
                tiles[mk+'_'+direction]=flag
        assert np.array_equal(seen,any_peak)
    return tiles


def pack(c,v,peaks,exclusion):
    ref,pos,y,den=raw(c)
    assert np.all(np.diff(pos)>0)
    tile_id=pos//N
    assert tile_id[-1]*N+N<=LENGTHS[c]
    first=np.r_[0,np.flatnonzero(np.diff(tile_id))+1]
    count=np.diff(np.r_[first,len(pos)])
    start=tile_id[first]*N
    x=pd.DataFrame(dict(chrom=c,start=start,end=start+N,n=count.astype('i4')))
    sequence(c,ref,pos,x,first)
    x=intervals(c,x,peaks,exclusion)
    for cut in [30,50]:
        e1,e2,l1,l2=low_membership(v,c,cut,pos)
        for e,a in FOLDS:
            state=(e1 if e==1 else e2).astype('i1')+2*(l1 if a==1 else l2)
            cnt=np.stack([np.add.reduceat(state==i,first,dtype='i4') for i in range(4)])
            assert (cnt.sum(axis=0)==count).all()
            label=np.where(2*cnt.max(axis=0)>count,cnt.argmax(axis=0),4).astype('i1')
            x[f's{cut}_{e}{a}']=label
            if cut==30:
                x[f'n_early_{e}{a}']=cnt[1]
                x[f'n_adult_{e}{a}']=cnt[2]
    # Rows of the original integer data are identical across pools. A tile's main value
    # is the unweighted average of its site-level fractions in each individual library.
    r=100*y[:,:,:3].astype('f8')/den[:,:,None]
    rates=np.add.reduceat(r,first,axis=0)/count[:,None,None]
    depths=np.add.reduceat(den,first,axis=0,dtype='i8')
    totals=np.add.reduceat(y[:,:,2],first,axis=0,dtype='i8')
    assert np.all(depths>0) and np.all(totals<=depths)
    np.testing.assert_allclose(np.einsum('ijk,i->jk',rates,count),r.sum(0),rtol=1e-8)
    np.testing.assert_array_equal(depths.sum(0),den.sum(0))
    np.testing.assert_array_equal(totals.sum(0),y[:,:,2].sum(0))
    # Compare direct base predicates for fixed and random regions, including the largest n.
    rng=np.random.default_rng(53780+int(c[3:]))
    for i in np.r_[0,len(x)-1,count.argmax(),rng.integers(len(x),size=3)]:
        mask=(pos>=start[i])&(pos<start[i]+N)
        assert mask.sum()==count[i]
        np.testing.assert_allclose(rates[i],r[mask].mean(axis=0))
    d=pd.DataFrame(rates.reshape(len(x),-1).astype('f4'),columns=KEYS)
    for j in range(16):
        d[f'cov{j}']=depths[:,j].astype('i4')
        assert np.array_equal(d[f'cov{j}'],depths[:,j])
        d[f'pooled{j}']=(100*totals[:,j]/depths[:,j]).astype('f4')
    good=(den>=5).all(axis=1)
    x['n5']=np.add.reduceat(good,first,dtype='i4')
    out=pd.concat([x,d],axis=1)
    assert out.start.is_unique and (out.n>0).all()
    path=KEEP/LOCATION/(c+'.parquet')
    out.to_parquet(path,compression='zstd',index=False)
    z=pd.read_parquet(path,columns=['start','n','total0','total15'],use_threads=False)
    assert z.equals(out[z.columns])
    primary=x.clean&(x.n>=5)
    return dict(chrom=c,basepairs=LENGTHS[c],tiles=len(x),dyads=int(x.n.sum()),clean=int(x.clean.sum()),
        clean_cg=int(x.loc[x.clean,'n'].sum()),primary=int(primary.sum()),n_primary=int(x.loc[primary,'n'].sum()),
        visible_primary=int((x.loc[primary,'n']-x.loc[primary,'masked_cg']).sum()),bytes=path.stat().st_size,
        sha256=hash_file(path),p12=hash_file(COUNT_PATH/'P12'/f'{c}.npz'),adult=hash_file(COUNT_PATH/'adult'/f'{c}.npz'),
        grid=hash_file(C/f'{c}.npz'))


def load(c,columns=None,verify=False):
    file=KEEP/LOCATION/(c+'.parquet')
    if verify:
        row=read(TAB/'tiles.tsv').query('chrom==@c')
        assert row.sha256.item()==hash_file(file)
    return pd.read_parquet(file,columns=columns,use_threads=False)


def main():
    regs=VAL/'regions.parquet'
    print('segments',hash_file(regs),'gaps',hash_file(GAP),flush=True)
    v=pd.read_parquet(regs,use_threads=False)
    assert len(v)==read(R/'investigations/valleys/results/region_counts.tsv').segments.sum()
    refs={mk:read(OUT/(mk+'.tsv.gz')) for mk in MARKS}
    excluded={**blacklists(),'gaps':bed(GAP)}
    write(BIO[['sample_id','stage','batch','sex','condition']].assign(offset=np.arange(len(BIO))),TAB/'libraries.tsv')
    stats=[]
    for c in AUTO:
        t=monotonic()
        p=pack(c,v,refs,excluded)
        stats.append(p)
        print(c,p['primary'],p['n_primary'],p['sha256'],'seconds',round(monotonic()-t,2),flush=True)
    h=pd.DataFrame(stats)
    assert h.dyads.sum()==18698728
    print(h.sum(numeric_only=True))
    write(h,TAB/'tiles.tsv')


if __name__=='__main__':main()
