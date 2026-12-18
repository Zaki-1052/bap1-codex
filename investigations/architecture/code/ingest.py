# investigations/architecture/code/ingest.py
"""Build independent fixed-bin representations of raw Hi-C, Dip-C and PC1."""
from common import *
import tarfile, h5py, time

def public():
    f=meta()
    color=np.full((len(f),N),np.nan)
    names=set()
    with tarfile.open(D/'GSE246785_mouse.cpg_b1m.color2.tar.gz','r|gz',bufsize=1024**2) as arc:
        for m in arc:
            if not m.isfile():continue
            name=Path(m.name).name.removesuffix('.cpg_b1m.color2')
            assert name not in names
            names.add(name)
            if name not in f.index:continue
            row=f.index.get_loc(name)
            vals=[line.split('\t') for line in arc.extractfile(m).read().decode().splitlines()]
            ids=[IX[c,int(k)] for c,k,v in vals]
            assert len(set(ids))==len(ids)
            color[row,ids]=[float(v) for c,k,v in vals]
    assert len(names)==6432 and len(names & set(f.index))==6005
    assert (np.isfinite(color[:,AUT]).sum(axis=1)>0).all()
    print('cell coverage',pd.Series(np.isfinite(color[:,AUT]).sum(axis=1)).describe())
    np.savez(W/'published.npz',colors=color,ids=f.index.to_numpy('U'))
    write(f.reset_index(),'cells.tsv.gz')
    ref=f.groupby(['pool','age','type','strain'],as_index=False).agg(n=('ultra','size'),mean=('ultra','mean'),sd=('ultra','std'),pairs=('pairs','sum'))
    write(ref,'public_design.tsv')
def read_cool(lib,ref):
    age,s=lib.split('_',1)
    d=pd.read_csv(CR/'map_depth.tsv',sep='\t')
    tot=d[(d.age==age)&(d['sample']==s)].iloc[0]
    path=Path(os.environ['LAB_RS'])/'hic/cool/cooltools/mark_saddle/dev_comparison/data/replicate_validation/coolers/100kb'/age/f'{s}.100kb.cool'
    with h5py.File(path) as f:
        assert f.attrs['storage-mode']=='symmetric-upper' and f.attrs['bin-size']==100000
        names=f['chroms/name'].asstr()[:].tolist()
        lengths=f['chroms/length'][:]
        assert all(lengths[names.index(c)]==v for c,v in LENGTH.items())
        ch=np.array(names)[f['bins/chrom'][:]]
        starts=f['bins/start'][:]
        assert (starts%100000==0).all()
        idx=np.array([IX[c,int((k+500000)//SIZE)*SIZE] if c!='chrM' else -1 for c,k in zip(ch,starts)],'i')
        wt=f['bins/weight'][:]
        assert f['bins/weight'].attrs['converged'] and not f['bins/weight'].attrs['divisive_weights']
        valid=pd.MultiIndex.from_arrays([ch,starts//100000]).isin(ref)
        assert valid.sum()==len(ref) and np.isfinite(wt[valid]).all()
        raw=np.zeros(N*(N+1)//2,dtype='I')
        bal=np.zeros_like(raw,dtype='d')
        total=cis=cis_auto=long_auto=omitted=0
        for j in range(0,f.attrs['nnz'],2000000):
            sl=slice(j,j+2000000)
            x,y,v=(f['pixels/'+k][sl].astype('i') for k in ('bin1_id','bin2_id','count'))
            assert (x<=y).all() and (v>0).all()
            inc=ch[x]==ch[y]
            total+=v.sum()
            cis+=v[inc].sum()
            x,y,v=x[(idx[x]>=0)&(idx[y]>=0)],y[(idx[x]>=0)&(idx[y]>=0)],v[(idx[x]>=0)&(idx[y]>=0)]
            a,b=idx[x],idx[y]
            same=(ch[x]==ch[y])&AUT[a]
            cis_auto+=v[same].sum()
            long_auto+=v[same&((y-x)>=100)].sum()
            h=np.maximum(a,b)
            k=h*(h+1)//2+np.minimum(a,b)
            # np.add.at handles repeated indices within each chunk.
            np.add.at(raw,k,v)
            keep=valid[x]&valid[y]
            np.add.at(bal,k[keep],(v[keep]*wt[x[keep]]*wt[y[keep]]))
        assert total==tot.total==f.attrs['sum'] and cis==tot.cis
        assert raw.sum()<=total and np.isfinite(bal).all()
    # The 100 kb cooler misses part of the cis denominator. Recover the 0 and
    # 5 kb diagonals from the same contacts' 5 kb parent file, where needed.
    excluded=0
    for c in AUTOS:
        m=np.load(WORK/'retained/contacts/maps'/f'{lib}_{c}.npy',mmap_mode='r')
        assert m.shape[0]==int(np.ceil(LENGTH[c]/5000))
        excluded+=int(m[:,:2].sum())
    np.savez(W/(lib+'.npz'),raw=raw,balanced=bal)
    return (lib,total,cis,cis_auto,long_auto,excluded,long_auto/(cis_auto-excluded),int(raw.sum()))
def lab():
    r=pd.read_csv(CR/'trans_reference.tsv.gz',sep='\t')
    ref=pd.MultiIndex.from_frame(r[['chrom','b100']])
    rows=[]
    for lib in LIB:
        t=time.time()
        row=read_cool(lib,ref)
        print(row,'seconds',round(time.time()-t,1))
        rows.append(row)
        write(pd.DataFrame(rows,columns=['sample','all','cis','aut_cis','aut_10mb','aut_lt10kb','ultra','major']),'lab_depth.tsv')
if __name__=='__main__':
    for stage in sys.argv[1:]:
        {'public':public,'lab':lab}[stage]()
