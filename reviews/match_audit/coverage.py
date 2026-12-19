# reviews/match_audit/coverage.py
"""Separate changes in total callable, modified and unmodified counts by assay."""
import numpy as np
import pandas as pd
import scipy
from scipy.stats import t
from extract import A,D,S,M,digest,version
from depth import raw_em
from audit import selected

def main():
    version()
    print("scipy",scipy.__version__)
    for p in [D/"audit.py",D/"depth.py",D/"extract.py",S]:digest(p)
    with np.load(S) as src:
        site,pos,count=[src[j] for j in ["site","pos","counts"]]
    z=pd.read_parquet(A/"windows.parquet",columns=["chrom"],use_threads=False)
    take,em_n,em,em_m=raw_em(z.chrom.values[site],pos)
    site=site[take]
    count=count[take,8:]
    evo_n=count[:,:,2]+count[:,:,3]
    evo_m=count[:,:,2]
    weights=pd.read_parquet(M/"gain_quadratic_main_weights.parquet",use_threads=False)
    cal=pd.read_csv(M/"calibration_gain_quadratic.tsv",sep="\t")
    assays={"evoC":(evo_n,evo_m,100.*evo_m/evo_n),"EM":(em_n,em_m,em)}
    rec=[]
    for r in cal.itertuples():
        _,_,s,sex=r.name.split("_")
        j=r.held_adult-8
        w=selected(weights,s,sex,"core","calibrated").set_index("site")
        data=pd.DataFrame(index=site)
        selection={"all":np.ones(len(site),bool)}
        for name,(d,m,y) in assays.items():
            # Use one normalization per assignment and chemistry, across all
            # represented CpGs in both arms, with equal weight per dyad.
            lr=np.log2(d[:,j+4]/d[:,j])
            rel=lr-lr[data.index.isin(w.index)].mean()
            selection[name]=np.abs(rel)<=np.log2(1.2)
            data[name+"_lr"]=lr
            data[name+"_T"]=y[:,j+4]-y[:,j]
            data[name+"_control"]=y[:,j]
            for label,x in [("all",d),("modified",m),("unmodified",d-m)]:
                assert x.min()>=0
                data[name+"_"+label+"_control"]=x[:,j]
                data[name+"_"+label+"_mutant"]=x[:,j+4]
        selection["both"]=selection["evoC"]&selection["EM"]
        for test,include in selection.items():
            means=data[include].groupby(level=0).mean()
            by=w.join(means,how="inner").join(z)
            for group,case in [("KR",True),("Ac",False)]:
                arm=by[by.case.eq(case)]
                assert arm.chrom.nunique()==19
                n=np.isin(site[include],arm.index).sum()
                for omit in ["none",*sorted(arm.chrom.unique())]:
                    tab=arm[arm.chrom!=omit]
                    y=tab[data.columns].mul(tab.weight,axis=0).sum()/tab.weight.sum()
                    row=dict(screen=s,sex=sex,test=test,arm=group,omit=omit,windows=len(tab),
                        dyads=n if omit=="none" else None,ess=tab.weight.sum()**2/(tab.weight**2).sum(),
                        mass=tab.weight.sum())
                    for name in assays:
                        for label in ["lr","T","control"]:
                            row[name+"_"+label]=y[name+"_"+label]
                        for label in ["all","modified","unmodified"]:
                            key=name+"_"+label
                            row[key]=np.log2(y[key+"_mutant"]/y[key+"_control"])
                    rec.append(row)
    result=pd.DataFrame(rec)
    result[result.omit.eq("none")].to_csv(D/"coverage_assignments.tsv",sep="\t",index=False,float_format="%.10g")
    fields=[x for x in result if x.startswith(("evoC_","EM_"))]
    both=result.groupby(["arm","test","omit"])[fields].mean()
    contrast=both.loc["KR"]-both.loc["Ac"]
    rows=[]
    for test in selection:
        y=contrast.loc[test]
        full=y.loc["none"]
        leave=y.drop(index="none")
        assert len(leave)==19 and np.isfinite(y).all().all()
        radius=t.ppf(.975,18)*np.sqrt(18/19*np.sum((leave-leave.mean())**2,axis=0))
        for k in fields:
            rows.append(dict(test=test,measure=k,KR=both.loc[("KR",test,"none"),k],
                       Ac=both.loc[("Ac",test,"none"),k],
                       estimate=full[k],lo=full[k]-radius[k],hi=full[k]+radius[k]))
    q=pd.DataFrame(rows)
    q.to_csv(D/"coverage_results.tsv",sep="\t",index=False,float_format="%.10g")
    print(q.query("test in ['all','both']").round(4).to_string(index=False))

if __name__=="__main__":
    main()
