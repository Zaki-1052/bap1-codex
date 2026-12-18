# investigations/asymmetry/extract.py
"""Measure separate, disjoint left and right intervals at symmetric offsets around fixed centers."""
from common import *
from measure import get_signal,binned_average,site_means,ecolumns,tracks
import subprocess,sys,pysam,pyarrow as pa,shutil
from concurrent.futures import ThreadPoolExecutor
from argparse import ArgumentParser
from functools import partial

HERE=Path(__file__).resolve().parent
STORE=W/"retained/asymmetry"
TAB=HERE/"results"
for f in [STORE,TAB]:f.mkdir(exist_ok=True,parents=True)
pa.set_cpu_count(1)
pa.set_io_thread_count(1)
# Positive absolute distances in bases, inclusive. Intervals of different scales can overlap.
BANDS=[(1,400),(201,800),(501,2000),(2001,5000),(5001,12500),(12501,50000)]
TRACK=tracks().query("role=='primary'").reset_index(drop=True)
col=TRACK.track.to_list()
CG=ecolumns()

def assemble():
    spine=[]
    x=pd.read_parquet(W/'retained/lineage/loci/anchors.parquet')
    x=x[x.primary]
    spine.append(pd.DataFrame(dict(chrom=x.chrom,center=x.center,reference='lineage',index=x.index,group=x.ref_type)))
    for name in ['atac','ub']:
        y=pd.read_parquet(W/f'retained/spatial/{name}.parquet')
        y=y[y.clean&y.clean_2k]
        spine.append(pd.DataFrame(dict(chrom=y.chrom,center=y.center,reference=name,index=y.index,group=y.direction)))
    q=pd.concat(spine,ignore_index=True)
    assert not q.duplicated(['chrom','center','reference']).any()
    q['id']=q.index
    q['center']=q.center.astype(int)
    print("centers",q.groupby('reference').size().to_dict(),flush=True)
    write(q,TAB/'centers.tsv.gz')
    return q

def request(chrom):
    d=read(TAB/'centers.tsv.gz')
    d=d.loc[d.chrom.eq(chrom)]
    refs=pd.concat(blacklists().values())
    refs=refs[refs.chrom==chrom]
    a=[]
    for band,(lo,hi) in enumerate(BANDS):
        cen=d.center.to_numpy()
        ok=(cen>=hi)&(cen+hi<LENGTHS[chrom])&~overlaps(cen-hi,cen+hi+1,refs.start,refs.end)
        g=d.loc[ok,['chrom','reference','center','id']].copy()
        c=g.center
        left=g.assign(start=c-hi,end=c-lo+1,side='L',band=band)
        right=g.assign(start=c+lo,end=c+hi+1,side='R',band=band)
        assert ((left.start+right.end-1)/2==c).all() and (left.end<=c).all() and (right.start>c).all()
        a.extend([left,right])
    z=pd.concat(a,ignore_index=True)
    assert len(z)>0 and (z.end>z.start).all() and (z.end<=LENGTHS[chrom]).all()
    return z

def dna(chrom,z):
    a,b=z.start.to_numpy(),z.end.to_numpy()
    with np.load(C/f'{chrom}.npz') as f:
        assert f["sample_id"].tolist()==qc_samples().sample_id.to_list()
        p=f["pos"]
        v=f["rates"]
        keep=(v>=0).all(axis=(1,2))
        pos=p[keep];rates=v[keep].astype('f8')
    z["nref"]=np.searchsorted(p,b)-np.searchsorted(p,a)
    n,r=site_means(pos,rates,a,b)
    assert np.isfinite(r[n>0]).all() and np.isnan(r[n==0]).all()
    z['ncg']=n
    assert (z.nref>=z.ncg).all()
    with pysam.FastaFile(str(FA)) as db:
        seq=np.frombuffer(db.fetch(chrom).upper().encode(),np.uint8)
    for key,mask in [('gc',(seq==67)|(seq==71)),('ns',seq==78)]:
        pref=np.cumsum(np.r_[False,mask],dtype='i4')
        z[key]=(pref[b]-pref[a])/(b-a)
    # Direct spot checks across bands, references and both sides.
    random=np.random.default_rng(int(chrom[3:])+62117)
    for _,g in z.groupby(["band","reference","side"]):
        i=int(random.choice(g.index))
        ok=(pos>=a[i])&(pos<b[i])
        assert int(ok.sum())==n[i]
        if ok.any():np.testing.assert_allclose(r[i],rates[ok].mean(axis=0),atol=.0001)
    return pd.concat([z,pd.DataFrame(r.reshape(len(z),-1)/10,columns=CG)],axis=1)

def collect(chrom):
    q=dna(chrom,request(chrom))
    a=q.start.to_numpy()
    b=q.end.to_numpy()
    assert min(a)>=0
    mat=np.empty((len(q),len(col)),np.float32)
    rng=np.random.default_rng(3913+int(chrom[3:]))
    for j,name in enumerate(col):
        signal=get_signal(chrom,name)
        mat[:,j]=binned_average(signal,a,b)
        # Direct independent partial-bin dot product for each width range.
        for band in range(len(BANDS)):
            k=int(rng.choice(np.flatnonzero(q.band.values==band)))
            bins=np.arange(a[k]//50,(b[k]-1)//50+1)
            weights=np.minimum((bins+1)*50,b[k])-np.maximum(50*bins,a[k])
            assert weights.sum()==b[k]-a[k]
            expect=np.dot(weights,signal[bins])/(b[k]-a[k])
            assert np.isclose(expect,mat[k,j],rtol=1e-5,atol=1.e-5)
    assert np.isfinite(mat).all() and np.min(mat)>-1.e-5
    out=pd.concat([q,pd.DataFrame(mat,columns=col)],axis=1)
    dest=STORE/(chrom+'.parquet')
    tmp=STORE/(chrom+'.partial')
    out.to_parquet(tmp,index=False,compression='zstd')
    tmp.replace(dest)
    print(chrom,len(q),dest.stat().st_size,flush=True)

def run(chrom,resume):
    dest=STORE/(chrom+'.parquet')
    if resume and dest.exists():
        assert pd.read_parquet(dest,columns=['id']).id.to_list()==request(chrom).id.to_list()
        return
    subprocess.run([sys.executable,__file__,'--chrom',chrom],check=True)

def verify():
    groups=[];files=[]
    for c in AUTO:
        f=STORE/(c+'.parquet')
        x=pd.read_parquet(f,columns=['id','reference','band','side','nref','ncg','start','end','ns'])
        assert not x.duplicated(['id','band','side']).any()
        a=x[x.side=='L'].reset_index(drop=True);b=x[x.side=='R'].reset_index(drop=True)
        assert a[['id','band']].equals(b[['id','band']])
        assert np.array_equal(a.end-a.start,b.end-b.start)
        z=a[['id','reference','band']].copy()
        z['calls']=np.minimum(a.ncg,b.ncg)
        z['eligible']=(z.calls>=3)&(a.ns+b.ns==0)
        z['eligible5']=(z.calls>=5)&(a.ns+b.ns==0)
        z['chrom']=c
        groups.append(z)
        files.append(dict(chrom=c,path=str(f),size=f.stat().st_size,sha256=hash_file(f),rows=len(x)))
    d=pd.concat(groups,ignore_index=True)
    out=d.groupby(['reference','band']).agg(n=('id','size'),chromosomes=('chrom','nunique'),median=('calls','median'),
                      eligible=('eligible','sum'),eligible5=('eligible5','sum')).reset_index()
    out["lo"]=out.band.map(lambda a:BANDS[a][0])
    out["hi"]=out.band.map(lambda a:BANDS[a][1])
    print(out.to_string(index=False),flush=True)
    write(out,TAB/'support.tsv')
    write(pd.DataFrame(files),TAB/'manifest.tsv')

if __name__=='__main__':
    p=ArgumentParser()
    p.add_argument('--workers',type=int,default=2)
    p.add_argument('--resume',action='store_true')
    p.add_argument('--chrom',choices=AUTO)
    args=p.parse_args()
    if args.chrom:collect(args.chrom)
    else:
        if shutil.disk_usage(STORE).free<70*1024**3:raise RuntimeError("storage reserve")
        if not args.resume:assemble()
        with ThreadPoolExecutor(args.workers) as pool:list(pool.map(partial(run,resume=args.resume),AUTO))
        verify()
