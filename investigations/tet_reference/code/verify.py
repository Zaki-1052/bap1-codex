# investigations/tet_reference/code/verify.py
"""Read independent genomic slices and rebuild dyads without the packed grids."""
from measure_pc import *
import contextlib,pysam

def main():
    rng=np.random.default_rng(1109)
    x=read(O/'elements.tsv.gz')
    tab=pd.read_parquet(K/'libraries.parquet').set_index(['id','window'])
    samples=read(R/'manifests/evoc_samples.tsv')
    k=read(O/'gene_regions.tsv.gz',low_memory=False)
    checks=[]
    with contextlib.ExitStack() as stack:
        seq=stack.enter_context(pysam.FastaFile(str(FA)))
        pc=[stack.enter_context(pyBigWig.open(str(f))) for age in AGES for f in tracks(age)]
        ev=[stack.enter_context(pyBigWig.open(str(P/f))) for _,row in samples.iterrows() for f in (row.mc,row.hmc)]
        for chrom in AUTO:
            for j in range(3):
                t=x if j<2 else k
                row=rng.choice(t[t.chrom==chrom].index)
                a=t.loc[row]
                start,end=(a.center-2000,a.center+2001) if j<2 else (a.start,a.end)
                bases=seq.fetch(chrom,start,end+1).upper()
                dyads=np.array([i for i in range(len(bases)-1) if bases[i:i+2]=='CG'],int)
                def fetch(ws):
                    return np.array([w.values(chrom,int(start),int(end+1),numpy=True) for w in ws])
                b=fetch(pc)
                v=fetch(ev)
                same=np.isfinite(b).all(0)
                b[:,~same]=np.nan
                both=np.isfinite(v[:,dyads]).all(0)
                use=dyads[both&(same[dyads]|same[dyads+1])]
                for lab in (['core','flank'] if j<2 else ['gene']):
                    z=use
                    if lab=='core':z=z[np.abs(z-2000)<=200]
                    if lab=='flank':z=z[np.abs(z-2000)>=501]
                    ref=tab.loc[(row,lab)]
                    assert len(z)==ref.n
                    if len(z)==0:continue
                    rev=np.stack([b[:,z],b[:,z+1]])
                    avg=np.nanmean(rev.astype('f8'),axis=0).mean(1)
                    expected=np.r_[avg,v[:,z].mean(1,dtype='f8')]*100
                    obs=ref.drop('n').to_numpy()
                    err=abs(expected-obs).max()
                    assert err<1e-5,(err,row,lab)
                    checks.append(dict(chrom=chrom,row=row,window=lab,n=len(z),max_err_pp=err))
    d=pd.DataFrame(checks)
    write(d,O/'spotchecks.tsv')
    print(d.groupby('window').agg(n=('row','size'),positions=('n','sum'),max_error_pp=('max_err_pp','max')))
    # Independent checks of every Bap1 aggregate in paired.tsv.
    groups=read(O/'paired.tsv.gz').query("minimum==1 and support=='common'")
    libs=read(O/'paired_libraries.tsv.gz')
    libs['key']=np.where(libs.stage.eq('adult'),'baKO_','baEarly_')+libs.key
    joint=libs.merge(groups,on=['key','group','window','n'],suffixes=['_x','_y'],validate='one_to_one')
    print(len(libs),len(joint),(joint.estimate_x-joint.estimate_y).abs().max())
    assert len(joint)==len(libs) and (joint.estimate_x-joint.estimate_y).abs().max()<1e-6
if __name__=='__main__':main()
