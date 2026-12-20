# reviews/synthesis_maturation/code/cg.py
"""Recreate the matched profiles using the exact CG coordinates of each reference set."""
from model import *
import h5py

def num_calls(grid,stage,chrom,expected,keep,select):
    f=W/f'quant/{stage}/{chrom}.npz'
    check(f,expected)
    with np.load(f) as h:
        assert h['sample_id'].tolist()==grid.loc[grid.stage==stage,'sample_id'].tolist()
        assert h['fields'].tolist()==['num_mC','num_hmC','num_modC','num_C','num_total']
        y=h['raw'][:,:,2:4]
    den=y[:,:,0]+y[:,:,1]
    use=y[keep][select].astype('i8')
    use[:,:,1]+=use[:,:,0]
    return point_rates(use),np.all(den[keep]>0,axis=1)
def generate():
    loci,weights=definitions()
    libs,q=samples()
    reports=read(A/'tiles.tsv').set_index('chrom')
    refs=read(PUB/'mapped_files.tsv').set_index('chrom')
    atlas=W/'atlas/dyads'
    expected=read(C/'reference_counts.tsv')
    expected=expected[expected.category.isin(SOURCES)].groupby(['category','half'])[['m','n']].sum()
    counts=np.zeros_like(expected)
    at_df=[]
    for cat in SOURCES:
        for half in [0,1]:
            f=atlas/f'{cat}_{half}.h5'
            at_df.append(dict(category=cat,half=half,path=str(f),bytes=f.stat().st_size,sha256=check(f)))
    write(at_df,'mature_input.tsv')
    with np.load(atlas/'coordinates.npz') as q:
        keys=q['all_cg'][q['keep']]
    assert len(keys)==18698755 and np.all(np.diff(keys)>0)
    records=[]
    outputs=[]
    for n,c in enumerate(CHROM,1):
        p=loci[loci.chrom==c]
        a,b=keys.searchsorted(np.array([n,n+1])*SHIFT)
        pos=keys[a:b]-n*SHIFT
        sel=mask_points(pos,p.center.to_numpy())
        subpos=pos[sel]
        src=W/'cg'/f'{c}.npz'
        check(src,reports.at[c,'grid'])
        with np.load(src) as h:
            observed=(h['rates']>=0).all(axis=(1,2))
            np.testing.assert_array_equal(h['pos'][observed],pos)
        arr=[]
        good=np.ones(len(pos),bool)
        for stage in ['P12','adult']:
            v,t=num_calls(libs,stage,c,reports.at[c,stage.lower()],observed,sel)
            arr.append(v)
            good&=t
        assert good.sum()==reports.at[c,'dyads']
        lab=np.hstack(arr)
        ok=good[sel]
        assert np.array_equal(np.isfinite(lab).all(1),ok)
        # The mature grid uses the rounded-track coverage. The Laas mapping also
        # requires positive coverage in the updated integer export (27 fewer CGs).
        f=W/'mixture_critique/mapped'/f'{c}.npz'
        check(f,refs.at[c,'sha256'])
        with np.load(f) as h:
            np.testing.assert_array_equal(h['pos10'],pos[good])
            assert h['ages'].tolist()==AGES
            ref=np.zeros((len(subpos),2,2),dtype='i4')
            ref[ok]=h['counts'][sel[good]]
            assert ((h['strand'][sel[good]]!=0)|(ref[ok,:,1].sum(1)==0)).all()
        val=point_rates(ref)
        mats=[]
        for cat in SOURCES:
            two=[]
            for half in [0,1]:
                with h5py.File(atlas/f'{cat}_{half}.h5') as h:
                    assert h.attrs['Category']==cat and h.attrs['Half']==half and h.attrs['grid_rows']==len(keys)
                    y=h['reads'][a:b,:].astype('i4')
                assert len(y)==len(pos)
                counts[expected.index.get_loc((cat,half))]+=y.sum(0)
                two.append(y[sel])
            if cat=='Granule':gg=np.column_stack([point_rates(t) for t in two])
            mats.append(point_rates(two[0]+two[1]))
        mature=np.column_stack(mats)
        assert mature.shape==(len(subpos),12)
        lab_names=['T'+str(i) for i in range(16)]
        outputs.append(profile(subpos,lab,p,ok,'lab',lab_names))
        for k,threshold,split in [(1,5,False),(1,5,True),(7,5,False),(12,5,False),(7,1,False),(7,10,False),(7,5,True)]:
            tag=f'c{k}_depth{threshold}'+('_halves' if split else '')
            data=np.column_stack([lab,val,mature[:,:k]]+([gg] if split else []))
            columns=lab_names+AGES+SOURCES[:k]+(HALVES if split else [])
            use=np.isfinite(data).all(1)&(ref[:,:,1].min(1)>=threshold)
            assert not np.any(use&~ok)
            outputs.append(profile(subpos,data,p,use,tag,columns))
            records.append(dict(chrom=c,coverage=tag,dyads=len(subpos),qualifying=use.sum(),lab_supported=ok.sum()))
        print(c,len(p),len(subpos),ok.sum(),flush=True)
    np.testing.assert_array_equal(counts,expected.values)
    write(records,'covered_cg.tsv')
    df=pd.concat(outputs,ignore_index=True)
    assert not df.duplicated(['row','coverage']).any()
    test=df[df.coverage.eq('lab')].set_index('row')
    worst=0
    for z in BANDS:
        archived=par(D/f'dna_{z}.parquet').set_index('row').loc[test.index]
        np.testing.assert_array_equal(test[z+'_n'],archived.nCG)
        a=test[[z+'_'+t for t in lab_names]].to_numpy(dtype=float)
        b=archived[lab_names].to_numpy(dtype=float)
        np.testing.assert_allclose(a,b,rtol=0,atol=1e-5)
        worst=max(worst,np.abs(a-b).max())
    print('16-pool lab and mature-nuclei counts verified, max deviation',worst,flush=True)
    df.to_parquet(KEEP/'cg.parquet',index=False,compression='zstd')
    print('completed',len(df),check(KEEP/'cg.parquet'))
if __name__=='__main__':generate()
