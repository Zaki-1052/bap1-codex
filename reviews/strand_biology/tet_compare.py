# reviews/strand_biology/tet_compare.py
"""Compare external 5hmC and total directional rates with substrate orientation and assay background."""
import argparse
import hashlib
import platform
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
import pandas as pd
from tet_panel import reverse

SCORES = ["A", "B", "TM", "TH", "E1", "E2", "D1"]
ENDPOINTS = ["WGBS_6h_pp","WGBS_18h_pp","ACE_0h_pp","ACE_12h_pp"]
MEASURES = ENDPOINTS + ["WGBS_pp_per_h","ACE_pp_per_h"]


def correlations(rate, scores, scope):
    fields = ["WGBS_pp_per_h", "ACE_pp_per_h", "ACE_0h_pp", "WGBS_6h_pp"]
    # Pearson on the complete set paired with its reorientation is a cosine on one
    # copy of each reverse-complement pair. Synthetic direction duplication adds no df.
    x = scores.copy()
    for name in fields:
        x[name] = scores.plus_word.str.slice(1,7).map(rate[name])
        x["d_" + name] = x[name] - scores.minus_word.str.slice(1,7).map(rate[name])
    for name in SCORES:
        x[name] = x["plus_"+name]
        x["d_"+name] = x["difference_"+name]
    assert x[fields].notna().all().all()
    for feat in fields + SCORES:
        for target in fields[:2]:
            yield dict(scope=scope,target=target,predictor=feat,r_forward=x[target].corr(x[feat]),
                       r_direction=x["d_"+target].corr(x["d_"+feat]))


def core(rate, scope):
    for core in ["ACGA","CCGA","CCGT","ACGC","CCGC","GCGA"]:
        names=[s for s in rate.index if s[1:5]==core]
        rc=[reverse(s) for s in names]
        assert len(names)==16 and set(names).isdisjoint(rc)
        w, b = rate.loc[names], rate.loc[rc]
        for field in MEASURES:
            d=w[field].values-b[field].values
            yield dict(scope=scope, core=core, partner=reverse(core), field=field,
                       n=len(d), positive=int((d>0).sum()), mean=w[field].mean(),opposite=b[field].mean(),
                       difference=d.mean(),min_difference=d.min(),max_difference=d.max())


def strands(df, scope):
    for label in "+-":
        d=df.query("scope==@scope and strand==@label")
        if d.calls.min()==0:
            raise ValueError("No coverage for at least one separate-strand profile")
        coverage=d.assign(f=100*d.protected/d.calls).groupby(["assay","hour","hexamer"]).f.mean()
        rate=pd.DataFrame({name:coverage.loc[assay,hour] for name,(assay,hour) in zip(
            ENDPOINTS,[("WGBS",6),("WGBS",18),("ACE",0),("ACE",12)],strict=True)})
        rate["WGBS_pp_per_h"]=(rate.WGBS_6h_pp-rate.WGBS_18h_pp)/12
        rate["ACE_pp_per_h"]=(rate.ACE_12h_pp-rate.ACE_0h_pp)/12
        yield rate,label


def run(args):
    args.out.mkdir(parents=True,exist_ok=False)
    d=pd.read_csv(args.counts,sep="\t")
    scores=pd.read_csv(args.scores,sep="\t")
    assert len(scores)==4096 and all(scores.plus_word.map(reverse)==scores.minus_word)
    print(args.scores.name, hashlib.sha256(args.scores.read_bytes()).hexdigest())
    correlations_all, by_core, by_strand = [], [], []
    for scope in ["expanded_nonCGI","all"]:
        rate=pd.read_csv(args.rates/(scope+".tsv"),sep="\t",index_col="hexamer")
        for field in ["WGBS","ACE"]:
            d1=rate.loc[rate.rc,field+"_pp_per_h"].values
            assert np.allclose(rate[field+"_pp_per_h"]-d1,rate[field+"_minus_rc_pp_per_h"])
        by_core.extend(core(rate,scope))
        correlations_all.extend(correlations(rate,scores,scope))
        arr=[]
        for data,strand in strands(d,scope):
            arr.append(data)
            by_strand.extend({**rec,"strand":strand} for rec in core(data,scope))
        for field in MEASURES:
            gaps = [a[field].values-a.loc[a.index.map(reverse),field].values for a in arr]
            print(scope,field,"plus/minus orientation concordance",np.corrcoef(gaps)[0,1])
    for name,tbl in [("core",by_core),("strand",by_strand),("correlations",correlations_all)]:
        df=pd.DataFrame(tbl)
        df.to_csv(args.out/(name+".tsv"),sep="\t",index=False,float_format="%.10g")
        if name=="strand":
            df=df.loc[df.field.isin(["ACE_pp_per_h","WGBS_pp_per_h"])]
        print(df.query("scope=='expanded_nonCGI'").round(4).to_string(index=False))


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    for name in ("rates","counts","scores","out"):
        p.add_argument(name,type=Path)
    print(datetime.now(timezone.utc),platform.python_version(),np.__version__,pd.__version__)
    run(p.parse_args())
    print(datetime.now(timezone.utc),"complete")
