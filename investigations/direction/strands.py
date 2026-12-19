# investigations/direction/strands.py
"""Restore the two separately reported Bismark positions on the mm10 plus-C grid.

Every retained site must add back to the original, independently collated
forward-plus-reverse count. Inverted mm9 intervals swap strand identities.
"""
import sys
from time import monotonic
from argparse import ArgumentParser
import json
from common import *
from pack_wgbs import TARGET,COV,SAMPLES
sys.path.insert(0,str(R/'investigations/sequence'))
import published as pub
from grid import get,pref,tiles
from cross_assembly import GR,RD,matches

HERE=Path(__file__).resolve().parent
TAB=HERE/'results'
KEEP=W/'retained/direction'
SRC=W/'downloads/acquisition'
COVARIATES=['chrom','s','e','rate','m','u']
REGISTRY=R/'investigations/acquisition/results'
SPACES=['WGBS','TAB','pilot']


def order(stage):
    if stage=='pilot':
        v=read(OUT/'wgbs_samples.tsv')
        assert list(v.sample_id)==SAMPLES
        for row in v.itertuples():
            path=COV/Path(row.file).name
            assert row.sample_id in path.name
            yield row.sample_id,path,row.sha256,row.n_rows
    else:
        m=pub.independent.control_meta().query('assay==@stage')
        assert len(m)==(4 if stage=='WGBS' else 8)
        for r in m.itertuples():
            assert r.assembly=='mm9' and r.technical in ([0] if stage=='WGBS' else [1,2])
            yield r.gsm,SRC/r.file,r.sha256_src,r.n_rows


def coordinates(c,stage):
    pos=get(c)[0]
    if stage=='pilot':
        with np.load(TARGET/(c+'.npz')) as a:
            original=a['pos']
            assert a['samples'].tolist()==SAMPLES
        ix=np.searchsorted(original,pos)
        np.testing.assert_array_equal(original[ix],pos)
        ar=np.arange(len(pos),dtype='i4')
        return pos,ar,np.zeros(len(pos),bool),len(pos),ix,ar
    lift=GR/f'{c}_align.tsv.gz'
    qc=read(RD/'reciprocal_lift.tsv').set_index('chr').loc[c]
    with lift.open('rb') as stream:assert hashlib.file_digest(stream,'md5').hexdigest()==qc.md5
    pair=read(lift)
    assert pair.mm9.is_unique and pair.mm10.is_monotonic_increasing
    orig=np.fromfile(GR/f'{c}_target.bin',dtype='<i4')
    sel=np.flatnonzero(matches(c))
    valid=pos[sel]
    ix=orig.searchsorted(valid)
    j=pair.mm10.searchsorted(valid)
    np.testing.assert_array_equal(orig[ix],valid)
    np.testing.assert_array_equal(pair.mm10.values[j],valid)
    old=pair.mm9.values[j].astype('i4')
    flip=(pair.strand.values[j]=='-')
    assert flip.sum()==read(pub.TAB/'cross_assembly.tsv').set_index('chrom').at[c,'reverse_match']
    i=old.argsort()
    assert np.min(np.diff(old[i]))>=2
    return old[i],sel[i],flip[i],len(pos),ix,sel


def previous(c,stage,name,ix):
    if stage=='pilot':
        with np.load(TARGET/f'{c}.npz') as ref:
            v=ref['counts'][ix,SAMPLES.index(name)].copy()
            v[:,1]+=v[:,0]
            return v
    with np.load(pub.independent.GRID/(name+'.npz')) as ref:
        return ref[c][ix]


def extract(stage,name,path,digest,rows,coord):
    assert hash_file(path)==digest
    dst=KEEP/f'{name}.npz'
    rec=dst.with_suffix('.json')
    signature=dict(engine=hash_file(Path(__file__)),name=name,sha256_input=digest,rows=int(rows),stage=stage,
                   grid=hash_file(pub.TAB/'grid.tsv'),lift=hash_file(pub.TAB/'cross_assembly.tsv'),
                   tab=hash_file(REGISTRY/'TAB_grid.tsv'),pilot=hash_file(OUT/'wgbs_qc.tsv'))
    if rec.exists():
        old=json.loads(rec.read_text())
        assert old['stamp']==signature and old['sha256']==hash_file(dst)
        return old
    counts={c:np.zeros((v[3],2,2),dtype='i4') for c,v in coord.items()}
    end={c:-1 for c in AUTO}
    seen=0
    for piece in read(path,names=COVARIATES,header=None,chunksize=1200000,
                      dtype=dict(chrom='category',s='i4',e='i4',m='i4',u='i4')):
        seen+=len(piece)
        assert (piece.s==piece.e).all() and min(piece.m.min(),piece.u.min())>=0
        total=piece.m.values+piece.u.values
        assert total.min()>0
        np.testing.assert_allclose(piece.rate,100.*piece.m.values/total,rtol=1.e-8,atol=1.e-7)
        for c,q in piece.groupby('chrom',observed=True,sort=False):
            if c not in coord:continue
            mm,ref_id,flip,_,_,_=coord[c]
            p=q.s.to_numpy()-1
            # Both records in Bismark coverage are one-based. A cytosine
            # on the reverse complement is at the G of the reference CpG.
            assert (np.diff(p)>0).all() and p[0]>end[c]
            end[c]=p[-1]
            ix=mm.searchsorted(p,side='right')-1
            sel=(ix>=0)&((p-mm[ix])<2)
            k=ix[sel]
            strand=np.logical_xor(p[sel]!=mm[k],flip[k]).astype(int)
            target=ref_id[k]
            m=q.m.to_numpy()[sel]
            n=m+q.u.to_numpy()[sel]
            assert not np.any(counts[c][target,strand,1])
            counts[c][target,strand,0]=m
            counts[c][target,strand,1]=n
    assert seen==rows
    notes=[]
    for c in AUTO:
        start,order,flips,num,ix,used=coord[c]
        restored=previous(c,stage,name,ix)
        n=counts[c][:,:,1]
        m=counts[c][:,:,0]
        np.testing.assert_array_equal(counts[c][used].sum(1),restored)
        assert (n>=m).all() and np.all(n>=0) and n.sum()==restored[:,1].sum()
        notes.append(dict(chrom=c,cohort=stage,sample=name,rows=int(len(used)),reverse_lift=int(flips.sum()),
                     plus=int((n[:,0]>0).sum()),minus=int((n[:,1]>0).sum()),reads=int(n.sum()),
                     modified=int(m.sum()),both=int((n.min(1)>0).sum()),both3=int((n.min(1)>=3).sum()),
                     max_depth=int(n.max())))
    np.savez_compressed(dst,**counts)
    with np.load(dst) as z:
        for c,a in counts.items():np.testing.assert_array_equal(z[c],a)
    result=dict(stamp=signature,sha256=hash_file(dst),bytes=dst.stat().st_size,qc=notes)
    tmp=rec.with_suffix('.partial')
    tmp.write_text(json.dumps(result,indent=2));tmp.replace(rec)
    return result


def run(stage):
    KEEP.mkdir(exist_ok=True)
    src=list(order(stage))
    print('paired strand order on mm10',stage,[i[0] for i in src],flush=True)
    mapping={c:coordinates(c,stage) for c in AUTO}
    qc=[];rows=[]
    for args in src:
        t=monotonic()
        r=extract(stage,*args,mapping)
        qc.extend(r['qc'])
        row=dict(sample=args[0],sha256=r['sha256'],bytes=r['bytes'],source=args[2],engine=r['stamp']['engine'])
        rows.append(row)
        print(args[0],r['bytes'],sum(q['both'] for q in r['qc']),round(monotonic()-t,1),flush=True)
    write(pd.DataFrame(qc),TAB/f'counts_{stage}.tsv')
    write(pd.DataFrame(rows),TAB/f'files_{stage}.tsv')


if __name__=='__main__':
    p=ArgumentParser()
    p.add_argument('stage',choices=SPACES)
    run(p.parse_args().stage)
