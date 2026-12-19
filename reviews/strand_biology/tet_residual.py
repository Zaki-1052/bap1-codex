# reviews/strand_biology/tet_residual.py
"""Check the directional relationship beyond 4-mers and sensitivity to shared core contexts."""
from datetime import datetime, timezone
from pathlib import Path
import argparse
import platform

import numpy as np
import pandas as pd
from tet_panel import reverse
from tet_rates import scores, cos


def residual(v, names):
    z = pd.Series(v, index=names)
    return (z - z.groupby(z.index.str.slice(1,5)).transform("mean")).to_numpy()


def report_split(d, order, scope):
    rc = np.array([order.index(reverse(s)) for s in order])
    values = {}
    for assay in ("WGBS","ACE"):
        mean, separate = scores(d, assay, order)
        values[assay] = {"mean":mean[f"{assay}_pp_per_h"], **separate}
    for stage in ("raw","within_core"):
        comps = {}
        for assay,data in values.items():
            comps[assay] = {}
            for tag,v in data.items():
                y = v-v[rc]
                comps[assay][tag] = y if stage=="raw" else residual(y, order)
        for label,left,right in (("WGBS_ACE","WGBS","ACE"), ("WGBS","WGBS","WGBS"),("ACE","ACE","ACE")):
            pairs = [(cos(u,v),np.mean(u*v)) for i,u in comps[left].items() for j,v in comps[right].items()
                     if "mean" not in (i,j) and (left!=right or (i<j and i[0]!=j[0] and i[1]!=j[1]))]
            yield dict(scope=scope, signal=stage, comparison=label, n_pairs=len(pairs),
                       cosine_of_means=cos(comps[left]["mean"],comps[right]["mean"]),
                       mean_cross_product=np.mean([p for _,p in pairs]),
                       median_cosine=np.median([a for a,_ in pairs]),min_cosine=min(pairs)[0],
                       max_cosine=max(pairs)[0])


def run(args):
    d = pd.read_csv(args.counts,sep="\t")
    order = sorted(d.hexamer.unique().tolist())
    assert len(order)==256
    results = []
    for scope,group in d.groupby("scope"):
        results.extend(report_split(group, order, scope))
    f=pd.DataFrame(results)
    print(f.round(5).to_string(index=False))
    f.to_csv(args.out,sep="\t",mode="x",index=False,float_format="%.11g")
    for assay,c in d.groupby("assay"):
        print(assay, c.groupby("scope").calls.sum().to_dict())
    q=pd.read_csv(args.qc,sep="\t")
    print(q.groupby(q.gsm.str.startswith("GSM596")).sum(numeric_only=True).to_string())


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    for key in ("counts", "qc","out"):
        p.add_argument(key,type=Path)
    print(datetime.now(timezone.utc),platform.python_version(),np.__version__,pd.__version__)
    run(p.parse_args())
    print(datetime.now(timezone.utc),"complete")
