# investigations/nanopore/regions.py
"""Preserve the reference analysis populations and exact held-out evoC counts."""
from argparse import ArgumentParser
import sys
from time import monotonic
from data import (np,pd,hash_file,verify,read,write,AUTO,TAB,KEEP,TMP,ACQ,SEQ,R,W)
from fetch import disk
# Restore the original search order after loading the shared study, which also modifies sys.path.
original_paths=list(sys.path)
sys.path.insert(0,str(SEQ.parent))
import populations as source
sys.path[:]=original_paths

SPLITS=['11','12','21','22']
NAMES=['all','stable','gain','loss','gain_both','gain_neither','gain_ac_loss','gain_ac',
       'loss_ac_loss','loss_ac','ub_gain','ring_gain','P20_high','P20_low']
SETS=[(name,key) for name in NAMES for key in
      (['00'] if name in ['all','ub_gain','ring_gain','P20_high','P20_low'] else SPLITS)]
LAB_COUNTS=['M','H','total','C']
assert SPLITS==[f'{e}{a}' for e,a in source.FOLDS]


def held(key):
    """Exactly the pools not used to screen on normal age change."""
    if key=='00':return np.arange(16).reshape(4,4)
    assert key in SPLITS
    design,test=source.age_indices(*map(int,key))
    assert not set(design).intersection(test.ravel())
    return test


def get(chrom):
    path=verify(TMP/'panel'/f'{chrom}.npz',TAB/'panel.tsv','chrom',value=chrom)
    with np.load(path) as f:
        assert f['subsets'].tolist()==[name+'_'+key for name,key in SETS]
        raw=f['lab']
        region=f['region']
        keep=f['index']
        groups={k:s for k,s in zip(SETS,f['masks'])}
        return dict(groups=groups,lab=raw,region=region,index=keep,
                    words=f['words'],shift=f['shifted'],other=f['cg21'],gc=f['gc'],start=f['start'])


def prepare(chrom,frames):
    x,sets,pos,sub,region,code,shift,other=source.prepare(chrom,frames)
    q=read(ACQ/'tiles.tsv').set_index('chrom').loc[chrom]
    assert hash_file(source.C/f'{chrom}.npz')==q.grid
    for stage in ['P12','adult']:
        assert hash_file(source.tiles.COUNT_PATH/stage/(chrom+'.npz'))==q[stage.lower()]
    ref,grid,raw,depth=source.tiles.raw(chrom)
    np.testing.assert_array_equal(pos,grid)
    assert raw.shape==(len(pos),16,4) and raw.max()<2**16
    assert np.array_equal(depth,raw[:,:,2]+raw[:,:,3])
    lab=raw[sub].astype('u2')
    del raw
    f=np.r_[0,np.flatnonzero(np.diff(region))+1]
    n=x.n.to_numpy()
    assert np.array_equal(np.diff(np.r_[f,len(region)]),n)
    assert np.all(pos[sub]//500==x.start.values[region]//500)
    assert len(x)==q.primary and len(sub)==q.n_primary
    means=np.add.reduceat(100.*lab[:,:,2]/depth[sub],f,axis=0)/n[:,None]
    np.testing.assert_allclose(means,x[[f'total{i}' for i in range(16)]].values,atol=1.e-5)
    # Independent equality checks of the reference study design before considering nanopore coverage.
    for key in SPLITS:
        e,a=map(int,key)
        design=np.array([e-1,e+1,a+7,a+9])
        design_means=means[:,design]
        delta=design_means[:,2:].mean(1)-design_means[:,:2].mean(1)
        # Group membership uses stored tile means. Report any double-precision boundary changes.
        for name,mask in [('gain',delta>=20),('loss',delta<=-20),('stable',np.abs(delta)<=5)]:
            flag=(mask&x.wide.values)!=sets[name,key]
            if flag.any():
                boundary=5 if name=='stable' else 20
                assert np.max(np.abs(np.abs(delta[flag])-boundary))<1.e-5
                print('boundary',chrom,name,key,np.count_nonzero(flag))
        assert np.all(sets['gain_both',key]<=sets['gain',key])
        assert not np.any(sets['gain_both',key]&sets['gain_neither',key])
        assert not np.any(sets['gain_ac_loss',key]&sets['gain_ac',key])
        assert not np.any(sets['loss_ac_loss',key]&sets['loss_ac',key])
    del ref
    masks=np.stack([sets[k] for k in SETS])
    gc=pd.read_parquet(W/'retained/acquisition/tiles'/f'{chrom}.parquet',
                       columns=['start','gc'],use_threads=False)
    idx=np.searchsorted(gc.start.values,x.start.values)
    np.testing.assert_array_equal(gc.start.values[idx],x.start.values)
    disk(lab.nbytes+50*2**20)
    file=TMP/'panel'/f'{chrom}.npz'
    np.savez_compressed(file,index=sub.astype('i4'),region=region.astype('i4'),words=code,shifted=shift,
                        cg21=other,masks=masks,lab=lab,start=x.start.values.astype('i4'),gc=gc.gc.values[idx],
                        subsets=[name+'_'+key for name,key in SETS])
    with np.load(file) as check:
        np.testing.assert_array_equal(lab,check['lab'])
        np.testing.assert_array_equal(masks,check['masks'])
    return dict(chrom=chrom,tiles=len(x),dyads=len(region),min_depth=depth[sub].min(),
                max_depth=depth[sub].max(),bytes=file.stat().st_size,sha256=hash_file(file))


def main():
    (TMP/'panel').mkdir(exist_ok=True)
    records=[]
    frames=source.regions()
    for chrom in AUTO:
        t=monotonic()
        record=prepare(chrom,frames)
        records.append(record)
        print(record,round(monotonic()-t,1),flush=True)
    rows=pd.DataFrame(records)
    assert rows.dyads.sum()==11838557 and rows.tiles.sum()==1486012
    write(rows,TAB/'panel.tsv')
    records=[]
    for k in ['00',*SPLITS]:
        for name,z in zip(['young_control','young_mutant','adult_control','adult_mutant'],held(k)):
            for i in z:records.append(dict(split=k,cohort=name,offset=i))
    write(pd.DataFrame(records),TAB/'held.tsv')


if __name__=='__main__':
    main()
