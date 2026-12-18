# investigations/acquisition/independent.py
"""Map the lab tiles and early-only RING1B sites to pilot WGBS and external adult cerebellar DNA assays."""
from tiles import *
from pack_wgbs import SAMPLES,TARGET

GRID=KEEP/'tab'
OTHER=KEEP/'outside'
REFERENCE=W/'retained/ring_dna'
PAIRS={1:[0,3],2:[1,2]}
assert SAMPLES==['ctrl_3139','ctrl_3200','mut_3201','mut_3391']
PUBLIC=['W7_1','T7_1','W7_2','T7_2','W79_1','T79_1','W79_2','T79_2']
ALL_DNA=[f'{k}{j}' for j in range(16) for k in ['total','hmc']]


def control_meta():
    roster=read(TAB/'TAB_files.tsv')
    g=read(TAB/'TAB_grid.tsv')
    m=roster.merge(g,on='gsm',suffixes=['_src',''],validate='1:1')
    assert np.array_equal(m.sha256_src,m.source)
    assert len(m)==12
    assert m.gsm.tolist()==[f'GSM{j}' for j in [4154655,4154656,4154657,4154659,4154660,4154661,
                                                4154663,4154664,4154665,4154667,4154668,4154669]]
    assert m.assay.tolist()==['WGBS','TAB','TAB']*4 and m.technical.tolist()==[0,1,2]*4
    assert m.week.tolist()==[7]*6+[79]*6 and m.rep.tolist()==[1]*3+[2]*3+[1]*3+[2]*3
    for row in m.itertuples():assert hash_file(GRID/f'{row.gsm}.npz')==row.sha256
    return m


def sources(c,meta):
    ref,pos,y,den=raw(c)
    grid=np.fromfile(REFERENCE/f'{c}_target.bin',dtype='<i4')
    assert len(pos)<=len(grid)
    keep=np.searchsorted(grid,pos)
    np.testing.assert_array_equal(grid[keep],pos)
    originals=[]
    for r in meta.itertuples():
        with np.load(GRID/f'{r.gsm}.npz') as z:v=z[c]
        assert v.shape==(len(grid),2)
        originals.append(v[keep])
    ag=np.stack(originals,axis=1).reshape(len(pos),4,3,2)
    a=np.stack([ag[:,:,0],ag[:,:,1:].sum(axis=2,dtype='i4')],axis=2).reshape(len(pos),8,2)
    assert np.array_equal(a.sum(axis=(0,1)),ag.sum(axis=(0,1,2))) and np.all(a[:,:,0]<=a[:,:,1])
    with np.load(TARGET/f'{c}.npz') as f:
        assert f['samples'].tolist()==SAMPLES
        np.testing.assert_array_equal(f['pos'],ref)
        pilot=f['counts'][ref.searchsorted(pos)].astype('i4')
    # The stored He second column is total coverage, lab WGBS second column is unmodified.
    pilot[:,:,1]+=pilot[:,:,0]
    assert (pilot>=0).all() and (pilot[:,:,1]>=pilot[:,:,0]).all()
    lab=(100.*y[:,:,[2,1]]/den[:,:,None]).reshape(len(pos),32)
    return pos,lab,a,pilot


def at_positions(pos,data,left,right):
    """Equal-weight mean over dyads with shared assay support, [left,right)."""
    i=pos.searchsorted(left);j=pos.searchsorted(right)
    n=j-i
    ag=np.empty((len(pos)+1,data.shape[1]),dtype='f8')
    ag[0]=0.
    np.cumsum(data,axis=0,dtype='f8',out=ag[1:])
    result=np.divide(ag[j]-ag[i],n[:,None],where=n[:,None]>0,out=np.full((len(n),data.shape[1]),np.nan))
    if len(pos) and (n>0).any():
        k=n.argmax()
        crude=(pos>=left[k])&(pos<right[k])
        np.testing.assert_allclose(result[k],data[crude].mean(0),atol=1.e-6)
    assert np.array_equal(np.isfinite(result).all(1),n>0)
    return n,result


def combine(c,frame,anchors,meta):
    pos,lab,a,pilot=sources(c,meta)
    rows=[]
    comp=[('he3',a,3,True),('he5',a,5,True),('b1',pilot[:,PAIRS[1]],1,False),('b2',pilot[:,PAIRS[2]],1,False)]
    ranges={'tiles':frame,'sites':anchors}
    for label,mat,depth,external in comp:
        ok=(mat[:,:,1]>=depth).all(axis=1)
        strength=mat[ok,:,1]
        observed=100.*mat[ok,:,0]/strength
        assert np.all(np.isfinite(observed)) and observed.min()>=0 and observed.max()<=100
        tag=PUBLIC if external else ['pilot_control','pilot_mutant']
        cols=tag+[k+'_depth' for k in tag]+ALL_DNA
        numbers=np.column_stack([observed,strength,lab[ok]])
        for category,loc in ranges.items():
            n,z=at_positions(pos[ok],numbers,loc.start.to_numpy(),loc.end.to_numpy())
            key=loc[['chrom','start','end','id']].copy().assign(n=n)
            out=pd.concat([key.reset_index(drop=True),pd.DataFrame(z.astype('f4'),columns=cols)],axis=1)
            assert len(out)==len(loc)
            if category=='tiles':
                same=n==loc.n.to_numpy()
                assert same.any()
                np.testing.assert_allclose(out.loc[same,ALL_DNA],loc.loc[same,ALL_DNA],atol=2.e-5)
            path=OTHER/f'{c}_{category}_{label}.parquet'
            out.to_parquet(path,compression='zstd',index=False)
            rows.append(dict(chrom=c,category=category,mode=label,cpg=int(ok.sum()),windows=len(n),
                    any_cg=int((n>0).sum()),three=int((n>=3).sum()),five=int((n>=5).sum()),
                    unique_calls=int(strength.sum()),bytes=path.stat().st_size,sha256=hash_file(path)))
    return rows


def loci():
    # One union of early-only assignments, with a stable RING1B row key.
    p=pd.read_parquet(TAB/'ring_early_only.parquet',columns=['chrom','center','row'],use_threads=False).drop_duplicates()
    assert p.row.is_unique
    return p.assign(start=p.center-200,end=p.center+201,id=p.row).sort_values(['chrom','start'])


def main():
    OTHER.mkdir(exist_ok=True)
    info=control_meta()
    a=loci()
    records=[]
    print(len(a),'sites',flush=True)
    for c in AUTO:
        t=monotonic()
        x=load(c,['chrom','start','end','n','clean',*ALL_DNA]).query('clean and n>=5')
        frame=x.assign(id=x.start//N)
        sub=a[a.chrom==c]
        rows=combine(c,frame,sub,info)
        records+=rows
        print(c,[(r['mode'],r['any_cg']) for r in rows if r['category']=='tiles'],round(monotonic()-t,1),flush=True)
    s=pd.DataFrame(records)
    write(s,TAB/'independent_grid.tsv')
    assert not s.duplicated(['category','chrom','mode']).any() and len(s)==19*8
    print(s.groupby(['category','mode']).sum(numeric_only=True))


if __name__=='__main__':main()
