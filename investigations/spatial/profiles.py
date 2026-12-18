# investigations/spatial/profiles.py
"""Average per-CpG and per-locus shape in 100 bp windows and validate the primary spatial analysis."""
from site_panel import *
from scipy import stats

BINS=np.arange(-2450,2500,100,dtype=int)
CENTERS=BINS+50
N=len(BINS)
ZONES=["core","inner","flank","outer"]
def partition(a):
    return {
       "primary":np.ones(len(a),bool),
       "isolated":a.isolated.to_numpy(),
       "distal":((a.tss_dist>2000)&(~a.cgi)).to_numpy(),
       "enhancer":a.wt_active_enh.to_numpy(),
       "proximal":(a.tss_dist<=2000).to_numpy(),
       "no_chr6_8":(~a.chrom.isin(["chr6","chr8"])).to_numpy(),
       "dense":((a.n_core>=3)&(a.n_flank>=6)).to_numpy()
    }

def summarize_profiles(mark):
    a=load_anchors(mark)
    masks=partition(a)
    nanchors=len(a)
    # Accumulate library values by position separately for each chromosome. Use integer thousandths.
    counts=np.zeros((nanchors,4),int)
    sums=np.zeros((nanchors,4,32),"i8")
    profiles=[]
    for chrom in AUTO:
        day=sites(mark,chrom)
        d=day[day.complete]
        idx=d.idx.to_numpy()
        dist=d.dist.to_numpy().astype("i4")
        rate=d[ecolumns()].to_numpy()
        zone=np.searchsorted([200,500,2000],np.abs(dist))
        np.add.at(counts,(idx,zone),1)
        np.add.at(sums,(idx,zone),rate)
        # Equal sites vs equal peaks among peaks with observations in a particular 100 bp bin.
        b=(dist-BINS[0])//100
        good=(b>=0)&(b<N)
        jj=idx[good]
        bb=b[good]
        vv=rate[good]
        mult=np.bincount(jj*N+bb,minlength=nanchors*N).reshape(nanchors,N)
        weights=1/mult[jj,bb]
        for group in ["loss","gain","other"]:
            for subset,mask in masks.items():
                chosen=mask & a.direction.eq(group).to_numpy()
                chosen_sites=chosen[jj]
                codes=bb[chosen_sites]
                r=vv[chosen_sites]
                w=weights[chosen_sites]
                nsites=np.bincount(codes,minlength=N)
                npeaks=np.bincount(codes,weights=w,minlength=N)
                assert np.max(abs(npeaks-npeaks.round()))<1e-5
                for unit in ["site","peak"]:
                    totals=np.column_stack([np.bincount(codes,weights=v if unit=="site" else v*w,minlength=N)
                                            for v in r.T])
                    df=pd.DataFrame(totals,columns=ecolumns())
                    df["chrom"]=chrom
                    df["group"]=group
                    df["subset"]=subset
                    df["unit"]=unit
                    df["distance"]=CENTERS
                    df["nsites"]=nsites
                    df["npeaks"]=npeaks.round().astype(int)
                    profiles.append(df)
        print(chrom,len(d),flush=True)
    computed=np.divide(sums,10*counts[...,None],where=counts[...,None]>0,out=np.full_like(sums,np.nan,dtype="f8")).reshape(len(a),4,16,2)
    data=np.load(MATRIX/(mark+".npz"))
    i=np.isin(data["row"],a.row)
    assert np.array_equal(data["row"][i],a.row)
    assert np.array_equal(counts[:,:3],data["n"][i])
    assert np.allclose(data["pp"][i],computed[:,:3],equal_nan=True,atol=.0005)
    print("Independent direct raw-site comparison: max(abs(delta)) pp",
          np.nanmax(abs(data["pp"][i]-computed[:,:3])),flush=True)
    np.savez_compressed(MATRIX/(mark+"_exact.npz"),counts=counts,sums=sums,rows=a.row)
    prof=pd.concat(profiles,ignore_index=True)
    write(prof,DIR/f"{mark}_profile_sums_by_chrom.tsv.gz",float_format="%.9g")
    summary=[]
    block=[]
    for (group,subset,unit),z in prof.groupby(["group","subset","unit"]):
        norm="nsites" if unit=="site" else "npeaks"
        by=z.groupby("distance").sum(numeric_only=True)
        val=by[ecolumns()].to_numpy()/by[norm].to_numpy()[:,None]/10
        values=components(val.reshape(-1,16,2)).transpose(1,0,2)
        effect=describe(group_means(values.transpose(1,0,2)))
        for k,name in enumerate(MARKS):
            y=values[:,:,k]
            b,se,df=fit_genotype(y,"adult")
            assert np.allclose(b,effect[:,1,k])
            out=pd.DataFrame(dict(group=group,subset=subset,unit=unit,mark=name,distance=by.index,nsites=by.nsites,
                       npeaks=by.npeaks,delta=b,lo=b-stats.t.ppf(.975,df)*se,hi=b+stats.t.ppf(.975,df)*se,
                       p12=effect[:,0,k],interaction=effect[:,2,k],ctrl_dev=effect[:,3,k],mut_dev=effect[:,4,k]))
            for j,s in enumerate(ALIAS):
                out[s]=y[j*4:j*4+4].mean(0)
            for j,s in enumerate(BIO.sample_id):
                out[s]=y[j]
            summary.append(out)
    allprof=pd.concat(summary,ignore_index=True)
    write(allprof,DIR/f"{mark}_profiles.tsv.gz",float_format="%.9g")
    print(allprof.query('group=="loss" and subset=="primary" and unit=="peak" and distance>=0 and distance<=1000')[
            ["mark","distance","npeaks","p12_ctrl","p12_mut","adult_ctrl","adult_mut","delta","lo","hi"]].round(2).to_string(index=False))

if __name__=="__main__":
    summarize_profiles(sys.argv[1])
