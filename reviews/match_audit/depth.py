# reviews/match_audit/depth.py
"""Compare coverage and rank effects across assays, independently tabulating EM weighted means."""
from zipfile import ZipFile
import json
import numpy as np
import pandas as pd
import scipy
from scipy.stats import t
from extract import D,S,A,I,M,LIB,version,digest
from audit import rank_weights,selected,check_pools


def raw_em(chrom,pos):
    path=I/"em_strands/input/cg_strands.zip"
    digest(path)
    sites=I/"direction/results/em_panel.parquet"
    digest(sites)
    targets=pd.read_parquet(sites,columns=["chrom","pos0","tail"],use_threads=False)
    # Resolve EM file ordering directly by tissue crosswalk.
    cross=I/"cohorts/results/deep_EM_evoC.tsv"
    digest(cross)
    link=pd.read_csv(cross,sep="\t").groupby("sample")
    assert link.size().eq(3).all() and link.em_sample.nunique().eq(1).all()
    names=link.em_sample.first().loc[LIB.sample_id.iloc[8:]].tolist()
    with ZipFile(path) as z:
        header=json.loads(z.read("manifest.json"))
        assert header["format"]=="mm10_forward_C_1based_F_then_R_uint32_n_uint16_freqC_x100_le"
        assert header["targets"]==len(targets)
        calls=np.stack([np.frombuffer(z.read(name+".bin"),dtype=[("coverage","<u4"),("freq","<u2")])
                        .reshape(-1,2) for name in names],axis=1)
    # Use reported percentages instead of recovering integer modified counts.
    idx=pd.MultiIndex.from_frame(targets[["chrom","pos0"]]).get_indexer(pd.MultiIndex.from_arrays([chrom,pos]))
    take=(idx>=0)&targets["tail"].values[idx]&(calls["coverage"].min((1,2))[idx]>=3)
    freq=calls["freq"][idx[take]]
    n=calls["coverage"][idx[take]]
    assert n.max()<10000
    c=np.rint(n.astype(float)*freq/10000)
    assert np.max(abs(10000*c/n-freq))<=0.5000001
    return take,n.sum(2),freq.mean(2)/100,c.sum(2)


def main():
    version()
    print("scipy",scipy.__version__)
    for p in [D/"audit.py",D/"extract.py",S]:digest(p)
    with np.load(S) as src:
        site,pos,count=[src[j] for j in ["site","pos","counts"]]
    z=pd.read_parquet(A/"windows.parquet",columns=["chrom","start"],use_threads=False)
    chrom=z.chrom.values[site]
    take,em_depth,em,_=raw_em(chrom,pos)
    n=count[:,:,2]+count[:,:,3]
    u=100.*count[:,:,2]/n
    print("covered",take.sum(),"out of",len(site))
    weights=pd.read_parquet(M/"gain_quadratic_main_weights.parquet",use_threads=False)
    cal=pd.read_csv(M/"calibration_gain_quadratic.tsv",sep="\t")
    prior=pd.read_csv(D/"assignments.tsv",sep="\t",dtype={"screen":"str"})
    records=[]
    totals=[]
    for row in cal.itertuples():
        s,sex,pre,post=check_pools(row)
        j=row.held_adult
        w=selected(weights,s,sex,"core","calibrated").set_index("site")
        ref=u[:,post].mean(1)-u[:,pre].mean(1)
        low,high=rank_weights(ref,site)
        df=pd.DataFrame(dict(low=low[take],high=high[take],
            evoC=u[take,j+4]-u[take,j],EM=em[:,j-4]-em[:,j-8],
            evoC_depth=np.log2(n[take,j+4]/n[take,j]),
            EM_depth=np.log2(em_depth[:,j-4]/em_depth[:,j-8])),index=site[take])
        fields=["evoC","EM","evoC_depth","EM_depth"]
        base=df[fields].groupby(level=0).mean()
        def by_rank(rank):
            keep=df[rank]>0
            denom=df.loc[keep,rank].groupby(level=0).sum()
            num=df.loc[keep,fields].mul(df.loc[keep,rank],axis=0).groupby(level=0).sum()
            return num.div(denom,axis=0)
        gap=by_rank("high")-by_rank("low")
        names=fields+["gap_"+v for v in fields]
        stats={}
        for group,case in [("KR",True),("Ac",False)]:
            results=[]
            for metric,tab in [("all",base),("high_low",gap.dropna())]:
                m=w[w.case.eq(case)].join(tab,how="inner").join(z)
                assert m.chrom.nunique()==19 and np.isfinite(m[fields]).all().all()
                num=m[fields].mul(m.weight,axis=0).groupby(m.chrom).sum()
                den=m.weight.groupby(m.chrom).sum()
                mean=num.sum()/den.sum()
                if metric=="all":
                    verify=prior.query("test=='core_calibrated_EM3' and sex==@sex and screen==@s and arm==@group")
                    np.testing.assert_allclose(mean.evoC,verify.total_adult.item(),atol=1e-8)
                    assert abs(mean.EM-verify.EM_adult.item())<.01
                leave=(num.sum()-num).div(den.sum()-den,axis=0)
                results.append(np.vstack([mean,leave]))
                records.append(dict(screen=s,sex=sex,group=group,metric=metric,windows=len(m),
                      ess=m.weight.sum()**2/(m.weight**2).sum(),mass=m.weight.sum(),**dict(mean)))
            stats[group]=np.column_stack(results)
        totals.append(np.stack((stats["KR"],stats["Ac"],stats["KR"]-stats["Ac"])))
    combined=np.stack(totals)
    avg=combined.mean(axis=0)
    rows=[]
    for group,b,v in zip(["KR","Ac","contrast"],avg,combined.swapaxes(0,1)):
        rad=t.ppf(.975,18)*np.sqrt(18/19*((b[1:]-b[1:].mean(0))**2).sum(0))
        for j,k in enumerate(names):
            rows.append(dict(group=group,measure=k,estimate=b[0,j],lo=b[0,j]-rad[j],hi=b[0,j]+rad[j],
                        minimum=v[:,0,j].min(),maximum=v[:,0,j].max()))
    pd.DataFrame(records).to_csv(D/"depth_assignments.tsv",sep="\t",index=False,float_format="%.10g")
    pd.DataFrame(rows).to_csv(D/"depth_results.tsv",sep="\t",index=False,float_format="%.10g")
    print(pd.DataFrame(rows).round(4).to_string(index=False))

if __name__=="__main__":
    main()
