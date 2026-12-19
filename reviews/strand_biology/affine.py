# reviews/strand_biology/affine.py
"""Check if both strand gaps and differences in means can follow one common affine map."""
import argparse
import hashlib
import platform
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
import pandas as pd
import scipy
from scipy.stats import t

PAIRS = ["M1", "M2", "F1", "F2"]


def calculate(rows, estimates):
    def get(group, measure):
        k = rows.at[(group, measure), "row"]
        return estimates[k]
    # First 4 rows are paired comparisons. The last estimates ratios of averages.
    def paired(group, measure):
        m = get(group, measure)
        return np.vstack((m,m.mean(axis=0)))

    out = {}
    for state in ("ctrl", "mut"):
        low = paired("gain_Aclow", state+"_mean")
        kr = paired("gain_KR", state+"_mean")
        np.testing.assert_allclose(kr-low,paired("gain_KR_minus_gain_Aclow",state+"_mean"))
        out[state+"_mean_Aclow_minus_KR"] = low-kr
    groups = ["gain_Aclow", "gain_KR"]
    x = out["ctrl_mean_Aclow_minus_KR"]
    y = out["mut_mean_Aclow_minus_KR"]
    assert x.min() > 0
    out["beta_between"] = y/x
    for g in groups:
        c, m = [paired(g, state+"_gap") for state in ("ctrl", "mut")]
        assert c.min() > 0
        out["beta_"+g] = m/c
        out["beta_between_minus_"+g] = y/x-m/c
    out["beta_Aclow_minus_KR"] = out["beta_gain_Aclow"]-out["beta_gain_KR"]
    return out


def run(args):
    for key in ["sides.tsv.gz","sides_omissions.npz"]:
        print(key,hashlib.sha256((args.source/key).read_bytes()).hexdigest())
    df = pd.read_csv(args.source/"sides.tsv.gz",sep="\t")
    with np.load(args.source/"sides_omissions.npz",allow_pickle=False) as z:
        est = z["estimates"]
        assert z["pairs"].tolist()==PAIRS
    assert est.shape==(len(df),len(PAIRS),20)
    np.testing.assert_allclose(df[PAIRS].to_numpy(),est[df.row,:,0],atol=1e-7)
    np.testing.assert_allclose(df.estimate.to_numpy(),est[df.row,:,0].mean(axis=1),atol=1e-7)
    data = []
    for rule in ["all3", "all1", "all5"]:
        chosen = df.query("rule==@rule and method=='strong'").set_index(["group","measure"])
        if ("gain_KR","ctrl_gap") not in chosen.index or ("gain_Aclow","ctrl_gap") not in chosen.index:
            print(rule, "not reported for both chromatin groups")
            continue
        for key, values in calculate(chosen,est).items():
            half = t.ppf(0.975,18)*np.sqrt(18)*values[-1,1:].std()
            data.append(dict(rule=rule,measure=key,pooled=values[-1,0],
                             chr_lo=values[-1,0]-half,chr_hi=values[-1,0]+half,
                             **dict(zip(PAIRS,values[:-1,0],strict=True))))
    table = pd.DataFrame(data)
    table.to_csv(args.out,sep="\t",mode="x",index=False,float_format="%.10g")
    print(table.round(4).to_string(index=False))


if __name__=="__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("source",type=Path)
    p.add_argument("out",type=Path)
    print(datetime.now(timezone.utc),platform.python_version(),np.__version__,pd.__version__,scipy.__version__)
    run(p.parse_args())
    print(datetime.now(timezone.utc),"complete")
