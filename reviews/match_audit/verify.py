# reviews/match_audit/verify.py
"""Verify window-pair classification using archived means and summarize calibration errors."""
import numpy as np
import pandas as pd
from extract import D,W,M,digest,version

def main():
    version()
    p=M/"prediction_gain_quadratic.tsv"
    digest(p)
    err=pd.read_csv(p,sep="\t").query("group!='all'").copy()
    err["worse"]=err.mse_adjusted>err.mse_unadjusted
    print(err.groupby("target").agg(rows=("name","size"),worse=("worse","sum"),before=("mse_unadjusted","mean"),
          after=("mse_adjusted","mean")).to_string())
    names=[f"{k}{j}" for k in ["total","hmc"] for j in range(16)]
    f=W/"acquisition/full_panel.parquet"
    digest(f)
    x=pd.read_parquet(f,columns=["chrom","start","flag_both","flag_k4","flag_ring","flag_ac_loss",
                 "flag_atac","external_n","W7","T7","gc","n",*names],use_threads=False)
    w=pd.read_parquet(M/"gain_quadratic_main_weights.parquet",use_threads=False)
    w=w.loc[(w["mode"]=="core")&(w.model=="calibrated")]
    records=[]
    for (e,a,sex,arm),g in w.groupby(["early","adult","test_sex","case"]):
        t=x.loc[g.site]
        for field in ["flag_k4","flag_ring","flag_atac"]:
            yes=t[field].to_numpy()
            records.append(dict(early=e,adult=a,sex=sex,arm="KR" if arm else "Ac",
                   flag=field,windows=len(t),positive=yes.sum(),weighted_positive=g.weight.to_numpy()@yes))
    pd.DataFrame(records).to_csv(D/"marker_overlap.tsv",sep="\t",index=False,float_format="%.10g")
    pair=pd.read_csv(D/"pairs.tsv.gz",sep="\t")
    expect=pd.read_csv(D/"pair_assignments.tsv",sep="\t")
    for (mode,s),group in pair.groupby(["mode","screen"]):
        a=x.loc[group.KR].reset_index(drop=True)
        b=x.loc[group.Ac].reset_index(drop=True)
        assert (a.flag_both&~a.flag_ac_loss&b.flag_ac_loss&~b.flag_both).all()
        assert (a.chrom==b.chrom).all() and ((a.start-b.start).abs()>=1000).all()
        e,h=divmod(s,10)
        for j,k in [(e-1,e+1),(h+7,h+9)]:
            for tag in ["total","hmc"]:
                cols=[tag+str(j),tag+str(k)]
                diff=a[cols].astype(float).mean(1)-b[cols].astype(float).mean(1)
                assert diff.abs().max()<5.0001
        if mode=="with_He7":
            assert min(a.external_n.min(),b.external_n.min())>=3
            for name in ["W7","T7"]:assert (a[name]-b[name]).abs().max()<=5.000001
        if mode=="with_gc_n":
            assert max((a.n/b.n).max(),(b.n/a.n).max())<=1.5
            assert (a.gc-b.gc).abs().max()<=25
        def delta(t):
            return np.stack([t[f"total{i+4}"].astype(float)-t[f"total{i}"].astype(float) for i in [10-h,12-h]])
        l,r=delta(a),delta(b)
        q=expect.loc[(expect["mode"]==mode)&(expect.screen==s)].set_index("measure")
        assert (q.pairs==len(a)).all()
        np.testing.assert_allclose(q.at["adult_contrast","value"],(l-r).mean(),atol=1.e-5)
        for threshold in [0,5]:
            for sign,name in [(1,"expected"),(-1,"reverse")]:
                events={"joint":((sign*l<-threshold)&(sign*r>threshold)).all(0),
                        "order":(sign*(r-l)>threshold).all(0)}
                for event,values in events.items():
                    assert q.at[f"rate_both_{name}_{threshold}_{event}","events"]==values.sum()
        print(mode,s,len(a),"matched criteria, contrasts, eight frequencies verified")
    q=pd.read_csv(D/"reproduction.tsv",sep="\t")
    print(int(q.checks.sum()),"checks",q.max_abs_err.max(),"maximum error")
    for p in sorted(D.glob("*.tsv*")):digest(p)

if __name__=="__main__":
    main()
