# investigations/contacts/code/raw_maps.py
"""Read the 5 kb replicate Coolers, retaining short cis diagonals and marginal counts."""
from common import *
import h5py
from concurrent.futures import ThreadPoolExecutor
import subprocess

DMAX=416  # Include margins around a 2 Mb central pixel
SIZES=MAR/'peaks/mm10.chrom.sizes'
RAWDIR=CACHE/'maps'
METRICS=['near','mid','far','trans']
def cool_path(age,s):
    if age=='adult': return COOL/'adult_reps'/f'{s}.5000.raw.cool'
    assert age=='P13'
    return COOL/'P13/reps'/f'{s}_merged.5000.cool'

def map_path(age,s,chrom):
    return RAWDIR / f'{age}_{s}_{chrom}.npy'

def chromsizes():
    return pd.read_csv(SIZES,sep='\t',header=None,index_col=0).iloc[:,0].loc[AUTOS].to_dict()

def read_sample(age,s):
    path=cool_path(age,s)
    with h5py.File(path,'r') as f:
        attrs=f.attrs
        print(path,dict(attrs),flush=True)
        assert attrs['format']=='HDF5::Cooler' and int(attrs['format-version'])==3
        assert attrs['storage-mode']=='symmetric-upper' and attrs['bin-size']==RES
        names=f['chroms/name'].asstr()[:].tolist()
        lens=f['chroms/length'][:]
        cs=chromsizes()
        chrom_ix=f['indexes/chrom_offset'][:]
        ix=f['indexes/bin1_offset'][:]
        assert len(ix)==attrs['nbins']+1 and ix[-1]==attrs['nnz']
        assert np.array_equal(np.diff(chrom_ix), (lens+RES-1)//RES)
        assert set(AUTOS)<=set(names)
        for c,n in cs.items():
            assert lens[names.index(c)]==n
        # Four distance ranges for depth checks. Sum row and column visibility in each.
        cov=np.zeros((len(ix)-1,4),dtype=np.float64)
        stats={k:0 for k in METRICS}
        h=f['pixels']
        assert np.issubdtype(h['count'].dtype,np.integer)
        total=0;cis=0
        for k,c in enumerate(names):
            lo,hi=chrom_ix[k:k+2]
            start=f['bins/start'][lo:hi]
            assert np.array_equal(start,np.arange(0,lens[k],RES))
            if c in AUTOS:
                band=np.zeros((hi-lo,DMAX+1),dtype=np.uint32)
            for row in range(lo,hi,4096):
                u,v=ix[row],ix[min(hi,row+4096)]
                a=h['bin1_id'][u:v].astype(np.int32)
                b=h['bin2_id'][u:v].astype(np.int32)
                x=h['count'][u:v]
                if not len(x): continue
                assert (a>=row).all() and (a<min(hi,row+4096)).all()
                assert np.all(b>=a) and np.all(x>0)
                assert (np.logical_or(a[1:]>a[:-1], (a[1:]==a[:-1])&(b[1:]>b[:-1]))).all()
                total+=x.sum(dtype=np.int64)
                in_cis=b<hi
                cis+=x[in_cis].sum(dtype=np.int64)
                d=b-a
                if c in AUTOS:
                    use=in_cis&(d<=DMAX)
                    band[a[use]-lo,d[use]]=x[use]
                # Treat the trans 5 kb bins outside autocontigs solely as coverage indicators.
                prop=np.where(~in_cis,3,np.where(d<4,0,np.where(d<=400,1,2)))
                for gen in (a,b):
                    cov += np.bincount(4*gen+prop,weights=x,minlength=4*(len(ix)-1)).reshape(-1,4)
                for j,qty in enumerate(np.bincount(prop,weights=x,minlength=4)):
                    stats[METRICS[j]]+=int(qty)
            if c in AUTOS:
                dest=map_path(age,s,c)
                # Safe conversion depends on the maximum observed count at all pixels.
                if band.max()<=np.iinfo(np.uint16).max: band=band.astype(np.uint16)
                elif band.max()>np.iinfo(np.uint32).max: raise OverflowError(str(path))
                np.save(dest,band,allow_pickle=False)
                del band
        assert total==attrs['sum']==sum(stats.values())
        assert cis==total-stats['trans']
        if 'cis' in attrs: assert cis==attrs['cis']
        assert np.array_equal(cov.sum(axis=0), 2*np.array(list(stats.values())))
        print(age,s,total,cis,stats)
        d=pd.DataFrame({'chrom':np.repeat(names,np.diff(chrom_ix)), 'start':f['bins/start'][:]})
        for i,m in enumerate(METRICS): d[m]=cov[:,i].astype(np.int64)
        d[d.chrom.isin(AUTOS)].to_parquet(RAWDIR/f'{age}_{s}_coverage.parquet',index=False)
        tsv(pd.DataFrame([{'age':age,'sample':s,'total':total,'cis':cis,**stats,
                          'file':path,'source':attrs['generated-by']}]), f'map_{age}_{s}.tsv')
        print('verified',path)

def build(pair):
    subprocess.run([sys.executable,'-B','-u',__file__,*pair],check=True)

def verify_loops():
    rows=[]
    for age in AGES:
        groups={k:pd.read_csv(CACHE/f'loops_{age}_{k}kb.tsv.gz',sep='\t') for k in [5,10,25]}
        for chrom in AUTOS:
            for s in SAMPLES:
                b=np.load(map_path(age,s,chrom),mmap_mode='r')
                for kb,frame in groups.items():
                    k=kb//5
                    v=frame.loc[frame.chr1.eq(chrom)]
                    a=(v.start1//RES).to_numpy()
                    h=(v.start2//RES).to_numpy()
                    assert np.all(v.start1%(k*RES)==0) and np.all(v.start2%(k*RES)==0)
                    ok=(h-a>=3*k)&(h-a+3*k<=DMAX)&(a>=k)&(h+2*k<=len(b))
                    a=a[ok];h=h[ok]
                    obs=np.zeros(len(a),dtype=np.int64)
                    for i in range(-k,2*k):
                        for j in range(-k,2*k):
                            obs+=b[a+i,h+j-a-i]
                    ref=v[s].to_numpy()[ok]
                    for i,r,o in zip(v.index[ok],ref,obs,strict=True):
                        rows.append((age,s,chrom,kb,i,r,o))
    tab=pd.DataFrame(rows,columns=['age','sample','chrom','kb','index','juicer','cooler'])
    tab['same']=tab.juicer==tab.cooler
    def summarize(d):
        return pd.Series({'n':len(d),'same':d.same.sum(),'same_fraction':d.same.mean(),
                          'correlation':np.corrcoef(d.juicer,d.cooler)[0,1],
                          'median_ratio':((d.cooler+1)/(d.juicer+1)).median(),
                          'mean_abs_difference':(d.cooler-d.juicer).abs().mean()})
    qc=tab.groupby(['age','sample','kb']).apply(summarize,include_groups=False).reset_index()
    print(qc.to_string(index=False))
    tsv(qc,'cooler_juicer.tsv')
    lib=[]
    for age in AGES:
        for s in SAMPLES:
            p=OUT/f'map_{age}_{s}.tsv'
            lib.append(pd.read_csv(p,sep='\t'))
    tsv(pd.concat(lib),'map_depth.tsv')
    # Distinguish possible sample or ordering differences from losses across file formats.
    cross=[]
    for (tp,k),d in tab.groupby(['age','kb']):
        ju=d.pivot(index='index',columns='sample',values='juicer').loc[:,SAMPLES].to_numpy()
        co=d.pivot(index='index',columns='sample',values='cooler').loc[:,SAMPLES].to_numpy()
        def residual(y):
            y=np.log1p(y)
            return y-y.mean(axis=1,keepdims=True)
        r=np.corrcoef(residual(ju).T,residual(co).T)[:6,6:]
        for i in range(6):
            for j in range(6): cross.append((tp,k,SAMPLES[i],SAMPLES[j],r[i,j]))
    tsv(pd.DataFrame(cross,columns=['age','kb','juicer','cooler','r_after_subtracting_loop_means']),
        'cooler_juicer_sample_identity.tsv')

def index_maps():
    input_files=[cool_path(age,s) for age in AGES for s in SAMPLES]+[SIZES]
    d=Path(os.environ.get('DIFFHIC_DATA', COOL/'diffhic/diffhic_troubleshoot'))
    for tp in AGES:
        prefix='' if tp=='adult' else 'P13_'
        input_files.extend(d/'results'/f'{prefix}raw_5x5_native_{kb}kb.rds' for kb in [5,10,25])
        input_files.append(d/'results'/f'diffhic_3x3_loops_{tp}.tsv')
    input_files.extend([d/'scripts/10_build_loop_table.R',d/'logs/regen_all.log',
                        d/'scripts/04_extract_native.R',ANNOT/'250123blacklist.bed',
                        TADS/'cre_artifact_blacklist.bed'])
    file_index(input_files,'map_files.tsv')

if __name__=='__main__':
    RAWDIR.mkdir(exist_ok=True)
    if len(sys.argv)==3: read_sample(*sys.argv[1:])
    else:
        info()
        if sys.argv[1:]!=['verify']:
            assert len(sys.argv)==1
            with ThreadPoolExecutor(max_workers=3) as pool:
                list(pool.map(build,[(age,s) for age in reversed(AGES) for s in SAMPLES]))
        verify_loops()
        index_maps()
