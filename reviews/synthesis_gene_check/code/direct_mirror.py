# reviews/synthesis_gene_check/code/direct_mirror.py
"""Independent coordinate and integer readback for every retained mirrored triplet."""
import numpy as np
import pandas as pd
from inputs import AUTO, OUT, GEN, register, dna_libraries, read, save, report_inputs, intervals
from dna import grouped_signals

def main():
    data=pd.read_parquet(register(OUT/"mirror_regions.parquet")).set_index("peak")
    by_site=read(OUT/"mirror_pairs.tsv.gz").groupby("peak")
    anchor=read(OUT/"mirror_anchors.tsv.gz").groupby("peak")
    pools,early=dna_libraries()
    index=read(GEN).set_index("chrom")
    genes,peaks=intervals()
    genes=genes.set_index("row_id")
    peaks=peaks.set_index("row_id")
    checks=[]
    for c in AUTO:
        pos,a,b,covered=grouped_signals(c,index,pools["sample"].tolist(),early)
        for row in data[data.chrom.eq(c)].itertuples():
            p=row.Index
            raw_peak=peaks.loc[p]
            assert raw_peak.use and raw_peak.Annotation=="K119ub_Up"
            start=anchor.get_group(p).anchor.values
            x=by_site.get_group(p).same.values
            y=by_site.get_group(p).neighbor.values
            assert len(start)==row.n_anchor and len(x)==len(y)==row.n_pairs
            assert np.all((start>=raw_peak.start)&(start<raw_peak.end))
            center=start.mean()
            assert abs(center-row.center)<1e-8
            err=np.abs((x-center)+(y-center))
            assert err.max()<=100.000001
            valid=peaks.loc[(peaks.chrom==c)&peaks.use&peaks.Annotation.eq("K119ub_Up")]
            away=np.r_[x,y]
            d=np.abs(away-center)
            assert d.min()>=max(5000,abs(start-center).max()+1000) and d.max()<=500000
            # A Boolean interval predicate independent of site annotations.
            near=valid.loc[valid.end.gt(away.min())&valid.start.le(away.max())]
            for q in near.itertuples():
                assert not ((away>=q.start)&(away<q.end)).any()
            discrepancy=[]
            for tag,idx,loc in [("anchor",row.focal,start),("same",row.focal,x),("neighbor",row.other,y)]:
                g=genes.loc[idx]
                assert g.iso and g.use and g.chrom==c
                assert np.all((loc>=g.start)&(loc<g.end))
                if tag=="anchor":
                    l,r=pos.searchsorted([max(g.start,raw_peak.start),min(g.end,raw_peak.end)])
                    np.testing.assert_array_equal(loc,pos[l:r][covered[l:r]])
                else:
                    assert np.all(abs(loc-g.tss)>2000)
                k=pos.searchsorted(loc)
                assert np.all(covered[k]) and np.array_equal(pos[k],loc)
                arr=np.concatenate([b[k],a[k]],axis=1)
                v=(arr[:,:,:3]*100.0/arr[:,:,3,None]).mean(0)
                for m,mark in enumerate("MHT"):
                    cols=[tag+"_"+mark+str(i) for i in range(16)]
                    discrepancy.extend(abs(data.loc[p,cols].values.astype(float)-v[:,m]))
                    data.loc[p,cols]=v[:,m]
            assert max(discrepancy)<1e-5
            checks.append(dict(chrom=c,peak=p,n_peak=len(start),n_pairs=len(x),
                               mean_error=err.mean(),max_error=err.max(),max_diff=max(discrepancy)))
        print(c,"checked triplets",len(checks),flush=True)
        del a,b
    z=pd.DataFrame(checks)
    assert len(checks)==len(data)
    save(z,"mirror_checks.tsv")
    print("maximum difference from stored single-precision site means",z.max_diff.max())
    data.reset_index().to_parquet(OUT/"direct_mirror.parquet",index=False,compression="zstd")
    report_inputs("mirror_direct")

if __name__=="__main__": main()
