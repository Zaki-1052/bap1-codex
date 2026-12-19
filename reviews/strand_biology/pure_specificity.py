# reviews/strand_biology/pure_specificity.py
"""How specifically can nuisance coefficients identify extra enzymes on purified reaction products?"""
import argparse
import platform
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
import pandas as pd

from tet_panel import reverse


def fit(x, y):
    a = np.column_stack([np.ones(len(y)), x.to_numpy()])
    coef, _, rank, _ = np.linalg.lstsq(a, y, rcond=None)
    assert rank == a.shape[1]
    return {**dict(zip(["constant",*x.columns],coef,strict=True)),
            "r2":1-np.mean((a@coef-y)**2)/np.var(y), "condition":np.linalg.cond(a)}


def differences(raw):
    p = raw-raw.loc[raw.index.map(reverse)].values
    return p


def run(args):
    scores = pd.read_csv(args.scores,sep="\t").set_index("plus_word")
    d1 = pd.read_csv(args.d1,sep="\t").set_index("hexamer")
    counts = pd.read_csv(args.balanced/"profiles.tsv",sep="\t")
    controls = pd.read_csv(args.balanced/"dnmt3a.tsv",sep="\t").set_index("word")
    base = pd.read_csv(args.balanced/"fits.tsv",sep="\t").query("scope=='balanced'").set_index("file")
    fits=[]
    for label,other in [("dukatz_r1","dukatz_r2"), ("dukatz_r2","dukatz_r1")]:
        d = counts.query("file==@label and bases==8 and probability==probability").set_index("word")
        q = scores.loc[d.index]
        y = 100*(d.left-d.right)/d.n
        hexamers = d.index.str.slice(1,7)
        predictors = q[["difference_A","difference_B","difference_TM"]].copy()
        predictors.columns=["A","B","TM"]
        for d1_method, values in [("ordinal",q.difference_D1),("log_HM",d1.loc[hexamers,"d_log_z_HM"])]:
            template = predictors.assign(D1=values.values)
            for nonlinear in (False,True):
                for auxiliary in (False,True):
                    model = template.copy()
                    if nonlinear:
                        for degree in (2,3):
                            model[f"A{degree}"]=differences(q.plus_A**degree)
                    if auxiliary:
                        p = controls[other]
                        p = (p-p.mean())/p.std(ddof=0)
                        model["other_trial"]=differences(p).loc[hexamers].values
                    z=fit(model,y.to_numpy())
                    if d1_method=="ordinal" and not nonlinear and not auxiliary:
                        for key in ("A","B","TM","D1"):
                            assert np.isclose(z[key],base.loc[label,key])
                    fits.append(dict(file=label, D1_profile=d1_method, nonlinear=nonlinear, auxiliary=auxiliary,
                                     n_words=len(y),**z))
    output = pd.DataFrame(fits)
    output.to_csv(args.out,sep="\t",mode="x",index=False,float_format="%.10g",na_rep="NA")
    print(output.round(4).to_string(index=False))


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    for key in ("balanced","scores","d1","out"):
        p.add_argument(key,type=Path)
    print(datetime.now(timezone.utc),platform.python_version(),np.__version__,pd.__version__)
    run(p.parse_args())
    print(datetime.now(timezone.utc),"complete")
