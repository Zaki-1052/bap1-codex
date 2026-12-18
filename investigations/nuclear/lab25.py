# investigations/nuclear/lab25.py
"""Coarsen lab 5 kb maps and balance 25 kb maps using one hictk release for both age groups."""
from maps import *
COOL=L/'hic/cool'
REPDIR=COOL/'cooltools/mark_saddle/dev_comparison/data/replicate_validation/coolers'
LAB25=CACHE/'lab25'
LAB25.mkdir(exist_ok=True)
SAMP=[f'{gt}_M{i}' for gt in ('ctrl','mut') for i in range(1,4)]
def raw_file(age,s):
    return COOL/('adult_reps/'+s+'.5000.raw.cool' if age=='adult' else 'P13/reps/'+s+'_merged.5000.cool')
def measured(age,s):
    return LAB25/(age+'_'+s+'.cool')
def check(src,stage):
    with h5py.File(src) as h:
        assert h.attrs['bin-size']==stage and h.attrs['storage-mode']=='symmetric-upper'
        lengths=dict(zip(h['chroms/name'].asstr()[:],h['chroms/length'][:]))
        assert all(lengths[c]==LENGTHS[c] for c in AUTO)
        return int(h.attrs['sum'])
def compare(out,s):
    ref=REPDIR/'25kb/adult'/(s+'.25kb.cool')
    with h5py.File(out) as h,h5py.File(ref) as r:
        assert r.attrs['sum']==h.attrs['sum'] and h.attrs['nnz']==r.attrs['nnz']
        for v in ['chroms/name','bins/chrom','bins/start','bins/end']:
            assert np.array_equal(h[v][:],r[v][:])
        # Compare three randomly positioned pixel chunks to the independent cooler pipeline.
        for i in np.random.default_rng(33223).integers(0,int(r.attrs['nnz'])-20000,3):
            for k in ['bin1_id','bin2_id','count']:
                assert np.array_equal(h['pixels/'+k][i:i+20000],r['pixels/'+k][i:i+20000])
        a=h['bins/GW_ICE']
        stored=a[:]
        if a.attrs['divisive_weights']:stored=1./stored
        gold=r['bins/weight'][:]
        assert r['bins/weight'].attrs['converged'] and not r['bins/weight'].attrs['divisive_weights']
        ok=np.isfinite(gold)&np.isfinite(stored)&(gold>0)&(stored>0)
        diff=np.log2(stored[ok]/gold[ok])
        print('comparison',s,ok.sum(),np.quantile(diff-np.median(diff),[0,.01,.5,.99,1]),flush=True)
        return dict(agree_pixels=60000,common_bins=int(ok.sum()),centered_abs_p99=float(np.quantile(abs(diff-np.median(diff)),.99)))
def get_one(age,s):
    src=raw_file(age,s)
    meta=read(R/'investigations/contacts/results/map_depth.tsv')
    m=meta.loc[meta.age.eq(age)&meta['sample'].eq(s)].iloc[0]
    assert Path(m.file)==src and m.total==check(src,5000)
    dest=measured(age,s)
    info=dest.with_suffix('.json')
    if dest.exists() and info.exists():
        d=json.loads(info.read_text())
        assert d['sha256']==hash_file(dest) and d['source_bytes']==src.stat().st_size and d['source_mtime']==src.stat().st_mtime_ns
        return d
    if space()<70:raise RuntimeError('space')
    pending=TEMP/(dest.stem+'.unverified.cool')
    if pending.exists():pending.unlink()
    run(HICTK+['zoomify',src,pending,'--resolutions',25000,'--no-copy-base-resolution','--tmpdir',TEMP])
    assert m.total==check(pending,25000)
    run(HICTK+['balance','ice',pending,'--mode','gw','--in-memory','--threads',1,'--name','GW_ICE',
               '--rescale-weights','--tmpdir',TEMP])
    with h5py.File(pending) as f:
        w=f['bins/GW_ICE']
        print(age,s,'weight fields',dict(w.attrs),np.nanquantile(w[:],[.02,.5,.98]),flush=True)
        assert 'divisive_weights' in w.attrs and w.attrs['converged']
        assert np.isfinite(w[:]).mean()>.7
    other=compare(pending,s) if age=='adult' else {}
    d=dict(age=age,sample=s,source=str(src),source_bytes=src.stat().st_size,source_mtime=src.stat().st_mtime_ns,
           path=str(dest),total=int(m.total),size=pending.stat().st_size,sha256=hash_file(pending),**other)
    pending.replace(dest)
    info.write_text(json.dumps(d,indent=2)+'\n')
    print(d,flush=True)
    return d
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--pilot',action='store_true')
    p.add_argument('--samples',nargs='+',choices=SAMP)
    args=p.parse_args()
    assert not (args.pilot and args.samples)
    run(HICTK+['--version'])
    names=['ctrl_M1'] if args.pilot else (SAMP if not args.samples else args.samples)
    rows=[get_one(age,s) for s in names for age in ['adult','P13']]
    if args.samples:base='lab25_'+'-'.join(args.samples)
    else:base='lab25_pilot' if args.pilot else 'lab25'
    write(pd.DataFrame(rows),TAB/(base+'.tsv'))
