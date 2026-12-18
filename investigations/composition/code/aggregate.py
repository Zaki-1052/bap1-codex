# investigations/composition/code/aggregate.py
"""Build reference counts for every laboratory-supported dyad. One public nucleus per source file."""
from atlas_metadata import *
from get_cells import NAMES
import pyarrow as pa
import pyarrow.parquet as pq
from concurrent.futures import ThreadPoolExecutor
from argparse import ArgumentParser
import json
import h5py

pa.set_cpu_count(1)
pa.set_io_thread_count(1)
DEST=LARGE/"dyads"
DEST.mkdir(exist_ok=True)
GRID=DEST/"coordinates.npz"
TILES=DEST/"tiles.parquet"
REGIONS=["14B","15B","16A","17A","18A"]
GEXT=[f"Granule_{r}" for r in REGIONS]
CGROUPS=[f"Granule_group{i}" for i in range(3)]
CATEGORIES=NAMES+GEXT+CGROUPS
# A base position and chromosome form a unique key without concatenating strings.
SHIFT=1<<28
assert all(LENGTHS[c]<SHIFT for c in AUTO)

def grid():
    coordinates=[]
    for i,c in enumerate(AUTO):
        with np.load(C/f"{c}.npz") as d:
            observed=(d['rates']>=0).all(axis=(1,2))
            coords=d['pos'].astype('i8')
            assert np.all(np.diff(coords)>0)
            coordinates.append(pd.DataFrame(dict(chrom=i+1,pos=coords,observed=observed)))
    df=pd.concat(coordinates,ignore_index=True)
    ref=df.chrom.to_numpy()*SHIFT+df.pos.to_numpy()
    keep=df.observed.to_numpy()
    assert np.all(np.diff(ref)>0) and len(df)==20383623 and keep.sum()==18698755
    np.savez(GRID,all_cg=ref,keep=keep)
    print("reference",len(ref),keep.sum(),hash_file(GRID))

def assignments():
    df=read(TAB/'reference_manifest.tsv')
    assert len(df)==391 and df.acc.is_unique and set(df.category)==set(NAMES)
    assert df.groupby('Sample').half.nunique().eq(1).all()
    # For additional stress tests split the 96 Granule nuclei by dissection, or the first three
    # levels of the published grouping. These group names are descriptive and may encode batch.
    g=df[df.category=='Granule'].copy()
    assert g.CellGroup.str.match('^c16_c0_c[012]_c[012]_r[0-4]$').all()
    reg=g.assign(category="Granule_"+g.CEMBARegion)
    cluster=g.assign(category='Granule_group'+g.CellGroup.str.split('_').str[2].str[-1])
    df=pd.concat([df,reg,cluster],ignore_index=True)
    assert set(df.category)==set(CATEGORIES)
    return df

def add_one(cell,ref,lookup,totals):
    file=LARGE/f"{cell.acc}.parquet"
    info=json.loads((LARGE/f"{cell.acc}.json").read_text())
    assert info['cell']==cell.cell and info['product_sha']==hash_file(file)
    z=pq.read_table(file,filters=[('ctx','in',[0,2])],use_threads=False).to_pandas()
    assert len(z)==info['cg'] and z['met'].sum()==info['mcg'] and z['cov'].sum()==info['cov_cg']
    # Each reverse-strand CpG names the plus-strand G, one base right of the dyad start.
    ch=z.ch.to_numpy('i8')
    coord=ch*SHIFT+z.pos.to_numpy()-z.ctx.to_numpy()//2
    match=np.searchsorted(ref,coord)
    assert np.array_equal(ref[match],coord),(cell.acc,"CG outside mm10")
    slots=lookup[match]
    use=slots>=0
    counts=z[['met','cov']].to_numpy()[use]
    indices=slots[use]
    # Both strands can be present in the same nucleus. Sum all observed counts.
    np.add.at(totals[:,0],indices,counts[:,0])
    np.add.at(totals[:,1],indices,counts[:,1])
    return dict(acc=cell.acc,category=cell.category,half=cell.half,n_all=len(z),
            n_common=use.sum(),m=counts[:,0].sum(),n=counts[:,1].sum(),both_strands=(np.diff(indices)==0).sum())

def aggregate(item,ref,lookup,n):
    (name,h),cells=item
    out=DEST/f"{name}_{h}.h5"
    data=DEST/f"{name}_{h}.tsv"
    arr=np.zeros((n,2),dtype='i4')
    stats=pd.DataFrame([add_one(row,ref,lookup,arr) for row in cells.itertuples()])
    assert np.array_equal(arr.sum(axis=0),stats[['m','n']].sum(axis=0))
    assert arr.max()<65536 and (arr[:,1]>=arr[:,0]).all()
    with h5py.File(out,"w") as file:
        file.create_dataset('reads',data=arr.astype("u2"),compression="lzf",shuffle=True,chunks=(32768,2))
        file.attrs['Category']=name
        file.attrs['Half']=h
        file.attrs['grid_rows']=n
        file.attrs['n_cells']=len(cells)
    print(name,h,len(cells),int(arr[:,1].sum()),np.round(np.mean(arr[:,1]>0),4),flush=True)
    write(stats,data)
    return stats

def check_sums(table):
    totals=table.groupby("category")[["m","n"]].sum()
    for subset in [GEXT,CGROUPS]:
        np.testing.assert_equal(totals.loc[subset].sum().values,totals.loc["Granule"].values)
    assert table[table.category.isin(NAMES)].acc.nunique()==391
    print(totals)

def get_grid():
    with np.load(GRID) as d:
        return d['all_cg'][d['keep']]

def get_counts(name,h=None,rows=None):
    if h is None:return get_counts(name,0,rows).astype('i4')+get_counts(name,1,rows)
    with h5py.File(DEST/f"{name}_{h}.h5","r") as handle:
        assert handle.attrs["Category"]==name and handle.attrs['Half']==h
        return handle['reads'][:] if rows is None else handle['reads'][rows]

def build():
    p=ArgumentParser()
    p.add_argument("--workers",type=int,default=3)
    p.add_argument("--mode",choices=["grid","collect","available","check"],required=True)
    args=p.parse_args()
    if args.mode=="grid":
        grid()
        return
    with np.load(GRID) as d:
        ref=d["all_cg"]
        ok=d["keep"]
        ix=np.where(ok,np.cumsum(ok)-1,-1).astype('i4')
        n=ok.sum()
    sets=list(assignments().groupby(["category","half"]))
    assert len(sets)==len(CATEGORIES)*2
    if args.mode=="check":
        tables=[]
        for (name,h),members in sets:
            f=read(DEST/f"{name}_{h}.tsv")
            assert f.acc.tolist()==members.acc.tolist()
            tables.append(f)
            arr=get_counts(name,h)
            assert arr.shape==(n,2)
            np.testing.assert_array_equal(arr.sum(axis=0),f[["m","n"]].sum().values)
        check_sums(pd.concat(tables,ignore_index=True))
        write(pd.concat(tables,ignore_index=True),TAB/"reference_counts.tsv")
        return
    if args.mode=="available":
        sets=[(key,df) for key,df in sets if all((LARGE/f"{a}.json").is_file() for a in df.acc)
                and not (DEST/f"{key[0]}_{key[1]}.tsv").is_file()]
    if args.mode=="collect":
        prov=read(TAB/"reference_provenance.tsv")
        assert len(prov)==391
    print("collect",len(sets),flush=True)
    with ThreadPoolExecutor(args.workers) as pool:
        results=list(pool.map(lambda item:aggregate(item,ref,ix,n),sets))
    if args.mode=="collect":
        counts=pd.concat(results,ignore_index=True)
        check_sums(counts)
        write(counts,TAB/"reference_counts.tsv")

if __name__=="__main__":build()
