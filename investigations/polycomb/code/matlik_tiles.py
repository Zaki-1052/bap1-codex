# investigations/polycomb/code/matlik_tiles.py
"""Convert independent normal H3K27me3 and input tracks to exact 1 kb means on autosomes."""
from matlik import *
from time import time

def narrow(bw,chrom,a,b,step):
    idx=np.arange(a,b,step,dtype='int64')
    ends=np.minimum(idx+step,b)
    record=bw.intervals(chrom,a,b)
    if not record:raise RuntimeError((chrom,a,b,'empty'))
    x=np.asarray(record,dtype=float)
    starts=x[:,0].astype('int64')
    stops=x[:,1].astype('int64')
    if not (starts[0]<=a and stops[-1]>=b and np.array_equal(stops[:-1],starts[1:])):
        raise ValueError((chrom,a,b,starts[0],stops[-1],len(starts),np.sum(stops[:-1]!=starts[1:])))
    starts[0]=a;stops[-1]=b
    values=x[:,2]
    assert np.isfinite(values).all() and (values>=0).all() and (stops>starts).all()
    accum=np.r_[0,np.cumsum((stops-starts)*values,dtype=float)]
    w=np.searchsorted(stops,ends,'left')
    integral=accum[w]+(ends-starts[w])*values[w]
    signal=(np.diff(np.r_[0,integral]))/(ends-idx)
    assert signal.min()>=-1e-7
    return signal.clip(min=0).astype('f4')

def tile(r):
    start=time()
    output=BASE/(r.gsm+'.npz')
    record=BASE/(r.gsm+'.json')
    if record.exists():
        entry=json.loads(record.read_text())
        assert entry['url']==r.url and entry['product_sha']==hash_file(output)
        return entry
    p=get(r)
    sha=hash_file(p)
    rng=np.random.default_rng(31275)
    val={}
    check=[]
    with pyBigWig.open(str(p)) as f:
        for chrom in AUTO:
            n=LENGTHS[chrom]
            if f.chroms(chrom)!=n:raise RuntimeError((chrom,f.chroms(chrom),n))
            vec=[narrow(f,chrom,a,min(a+5000000,n),1000) for a in range(0,n,5000000)]
            val[chrom]=np.concatenate(vec)
            assert len(val[chrom])==(n+999)//1000
            for j in rng.integers(0,len(val[chrom])-1,size=7):
                a=j*1000
                exact=f.stats(chrom,int(a),int(a+1000),exact=True,type='mean')[0]
                if exact is None:raise ValueError((r.gsm,chrom,a,'no coverage'))
                check.append(abs(float(val[chrom][j])-exact))
                np.testing.assert_allclose(val[chrom][j],exact,rtol=1e-6,atol=1e-7)
    np.savez_compressed(output,**val)
    v=np.concatenate(list(val.values()))
    row=dict(gsm=r.gsm,title=r.title,age=r.age,role=r.role,reps=r.reps,url=r.url,bytes=p.stat().st_size,source_sha=sha,
             product_sha=hash_file(output),tiles=len(v),fraction_zero=float(np.mean(v==0)),mean=float(v.mean()),
             median=float(np.median(v)),q99=float(np.quantile(v,.99)),spot_checks=len(check),max_error=max(check))
    record.write_text(json.dumps(row,indent=2))
    print(datetime.now(timezone.utc).isoformat(),r.gsm,r.title,len(v),row['median'],row['q99'],round(time()-start,2),flush=True)
    # Keep the first public source and its URL for independent direct tests. Others can be re-fetched.
    if r.gsm!='GSM6957461':p.unlink()
    return row

def main():
    d=manifest()
    print('pyBigWig',pyBigWig.__version__)
    rows=[]
    for r in d.itertuples():
        rows.append(tile(r))
    write(pd.DataFrame(rows),TAB/'matlik_tracks.tsv')
if __name__=='__main__':
    main()
