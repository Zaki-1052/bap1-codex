# investigations/polycomb/code/precision_input.py
"""Create the fixed H3K27me3 count families and a disjoint 10 kb TMM background."""
from fragment_quant import *
from datetime import datetime,timezone

DATA=RET/'raw_models'
BIN=10000
MODES=['map30','unique']

def panels():
    q=read_panel(use='all')
    x=q[q.epi_ac].copy().reset_index(drop=True)
    assert len(x)==9132 and x.direction.eq('gain').sum()==5037
    x=center_window(x,4001)
    x['overlap']=counts(x,x)-1
    assert x.overlap.min()==0
    a=read(TAB/'original_me3_ac.tsv.gz')
    a=a[a.clean].copy()
    a['landmark']='legacy_'+a.index.astype(str)
    ub=read(OUT/'ub.tsv.gz')
    a['gain_summit']=overlap_mask(a,point(ub[ub.clean&ub.valid_summit&ub.direction.eq('gain')]))
    assert len(a)==17747 and a.gain_summit.sum()==4961
    b=read(TAB/'late_reference.tsv.gz')
    b['landmark']='reference_'+b.index.astype(str)
    b=center_window(b,4001)
    b['near_active']=overlap_mask(b,x)
    assert (~b.held).sum()==11393
    active=x[['landmark',*COLUMNS,'center','direction','held','overlap','epi_me3','epi_me3_mut','me3_d','e_me3_d']].copy()
    historic=a[['landmark',*COLUMNS,'center','width','Fold','FDR','gain_summit']].copy()
    reference=b[['landmark',*COLUMNS,'center','held','also_P60','active_reference','near_active']].copy()
    return {'active':active,'historic':historic,'reference':reference}

def bin_grid(p):
    lengths=np.asarray([LENGTHS[c]//BIN for c in AUTO])
    n=lengths.sum()
    b=(np.arange(n)-np.repeat(np.cumsum(lengths)-lengths,lengths))*BIN
    d=pd.DataFrame(dict(chrom=np.repeat(AUTO,lengths),start=b,end=b+BIN))
    other=clean(d).clean&~overlap_mask(d,bed(GAPS))
    for u in p.values():
        other &= ~overlap_mask(d,u)
    print('10kb autosomal bins',n,'unmasked and away from all windows',other.sum(),flush=True)
    d['background']=other
    assert d.background.sum()>100000 and d.chrom.nunique()==19
    return d

def prep(lab):
    info=read(R/'investigations/fragments/results/public_metadata.tsv')
    info=info.set_index('public_name')[['run_accession','age','collection_date','sex','xml_title','tissue']]
    current=inputs(lab)
    assert current.rep.to_list()==np.repeat(np.arange(1,5),2).tolist()
    assert current.condition.to_list()==['ctrl','mut']*4
    for mode in MODES:
        y,observed=matrix(lab,mode=mode)
        assert current.key.equals(y.key)
        current[mode]=y.depth
    current=current.join(info,on='label',validate='1:1')
    assert current.age.notna().all() and current.tissue.eq('cerebellum').all()
    assert current.groupby('rep').age.nunique().eq(1).all()
    assert current.groupby('rep').sex.nunique().eq(1).all()
    assert current.groupby('rep').collection_date.nunique().eq(1).all()
    assert current.xml_title.str.endswith('control').equals(current.condition.eq('ctrl'))
    if lab=='early':
        assert current.age.eq('P12').all()
        assert current.sex.eq('female').sum()==6 and current.collection_date.nunique()==2
    elif lab=='adult':
        assert current.key.equals(current.run_accession)
        assert current.age.to_list()==['P68']*2+['P50']*2+['P61']*4
        assert current.sex.eq('male').all() and current.collection_date.nunique()==3
    return current

def readcounts(r,p,g):
    print(datetime.now(timezone.utc).isoformat(),r.key,flush=True)
    assert hash_file(r.path)==r.sha256
    raw=pd.read_parquet(r.path,use_threads=False)
    assert len(raw)==r.expected and raw.ch.is_monotonic_increasing
    group=raw.groupby('ch').indices
    coords=pd.concat([d[['landmark',*COLUMNS]] for d in p.values()],ignore_index=True)
    assert coords.landmark.is_unique
    sets=coords.groupby('chrom').indices
    binned=g.groupby('chrom').indices
    counts={k:np.zeros(len(coords),dtype='i4') for k in MODES}
    depth={k:0 for k in MODES}
    bg={k:np.zeros(len(g),dtype='i4') for k in MODES}
    for ch,i in sets.items():
        chromosome=int(ch[3:])
        y=raw.iloc[group[chromosome]]
        # Re-count only the windows in this analysis, using the integer midpoint of the covered bases.
        a=y.left.to_numpy(dtype='i8')
        b=y.span.to_numpy(dtype='i8')
        assert a.min()>=0 and (a+b).max()<=LENGTHS[ch] and b.min()>0
        midpoint=a+(b-1)//2
        v=coords.iloc[i]
        j=binned[ch]
        assert np.array_equal(g.start.to_numpy()[j],np.arange(len(j))*BIN)
        keep=y.mapq.to_numpy()>=30
        # Alternative unique endpoint implementation after MAPQ filtering.
        pos={'map30':midpoint[keep]}
        valid=y.loc[keep,['left','span']]
        pos['unique']=pos['map30'][~valid.duplicated(keep='first').to_numpy()]
        for k,w in pos.items():
            depth[k]+=len(w)
            u=np.sort(w)
            counts[k][i]=np.searchsorted(u,v.end)-np.searchsorted(u,v.start)
            block=np.bincount(w//BIN,minlength=len(j))
            assert block.sum()==len(w)
            bg[k][j]=block[:len(j)]
            for h in (0,len(j)//2,len(j)-1):
                assert int(((w>=h*BIN)&(w<(h+1)*BIN)).sum())==int(block[h])
    old=pd.read_parquet(DEST/(r.key+'.parquet'),use_threads=False).set_index('landmark')
    assert (old.index.is_unique and coords.landmark.isin(old.index).all())
    for k in MODES:
        assert depth[k]==getattr(r,k)
        for name,d in p.items():
            use='body' if name=='historic' else 'local'
            ix=old.loc[d.landmark,k+'_'+use].to_numpy()
            new=pd.Series(counts[k],index=coords.landmark).loc[d.landmark].to_numpy()
            np.testing.assert_array_equal(ix,new)
        assert 0<bg[k].sum()<=depth[k]
    return {k:pd.Series(v,index=coords.landmark) for k,v in counts.items()},bg

def execute(lab):
    DATA.mkdir(exist_ok=True)
    p=panels();g=bin_grid(p)
    current=prep(lab)
    count={k:{} for k in MODES}
    grid={k:{} for k in MODES}
    for r in current.itertuples():
        res,bg=readcounts(r,p,g)
        for k in MODES:
            count[k][r.key]=res[k]
            grid[k][r.key]=bg[k][g.background]
    files=[]
    for k in MODES:
        y=pd.DataFrame(count[k])
        assert len(y)==sum(len(x) for x in p.values()) and y.min().min()>=0
        for name,d in p.items():
            out=d.join(y,on='landmark',validate='1:1')
            assert out[current.key].notna().all().all()
            fn=TAB/f'raw_{lab}_{name}_{k}.tsv.gz'
            write(out,fn)
            files.append((fn,len(out),hash_file(fn)))
        bg=g[g.background][COLUMNS].copy().reset_index(drop=True)
        d=pd.concat([bg,pd.DataFrame(grid[k])],axis=1)
        assert len(d)==len(bg) and d.notna().all().all()
        fn=DATA/f'{lab}_background_{k}.tsv.gz'
        write(d,fn)
        files.append((fn,len(d),hash_file(fn)))
    write(current,TAB/f'raw_{lab}_samples.tsv')
    write(pd.DataFrame(files,columns=['file','n','sha256']),TAB/f'raw_{lab}_manifest.tsv')
    print(current[['key','role','age','sex','collection_date','map30','unique']].to_string(index=False))

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('lab',choices=['early','adult'])
    execute(p.parse_args().lab)
