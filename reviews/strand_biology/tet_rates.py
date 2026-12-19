# reviews/strand_biology/tet_rates.py
"""Estimate TET3-CD endpoint slopes and check orientation, assay concordance and denominators."""
import argparse
import itertools
import platform
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
import pandas as pd
from tet_panel import slopes, reverse

UNITS = {"WGBS": [6,18,-1], "ACE": [0,12,1]}
SCORE_NAMES = ["A","B","TM","TH","E1","E2","D1"]


def cos(a,b):
    return (a @ b) / np.sqrt((a @ a)*(b @ b))


def measure(observed, basis, index_rc):
    return dict(r=np.corrcoef(observed, basis)[0,1],
                rc_cosine=cos(observed-observed[index_rc], basis-basis[index_rc]),
                rmse=np.sqrt(np.mean((observed-basis)**2)), max_abs=np.max(np.abs(observed-basis)),
                n_close=int((np.abs(observed-basis)<1e-7).sum()))


def scores(d, assay, order):
    t1, t2, sign = UNITS[assay]
    sub = d.query("assay==@assay")
    df = sub.groupby(["hour","rep","hexamer"])[["calls","protected"]].sum()
    assert len(df)==1536 and df.calls.min()>0
    wide = (100*df.protected/df.calls).unstack("hexamer").loc[:,order]
    assert np.array_equal(wide.loc[t1].index,wide.loc[t2].index)
    result = {f"{assay}_{t}h_pp":wide.loc[t].mean().values for t in [t1,t2]}
    prefix = f"{assay}_pp_per_h"
    result[prefix] = (wide.loc[t2].mean().values-wide.loc[t1].mean().values)*sign/(t2-t1)
    for t in [t1,t2]:
        result[f"{assay}_{t}h_n"] = df.calls.loc[t].groupby("hexamer").sum().reindex(order).values
    separate = {}
    # All 9 pairs, without assuming replicates are longitudinal or treating pairs as independent.
    for i,j in itertools.product("ABC", repeat=2):
        separate[i+j] = (wide.loc[t2,j].values-wide.loc[t1,i].values)*sign/(t2-t1)
    assert np.allclose(np.mean(list(separate.values()),axis=0), result[prefix])
    depth = df.calls.values
    print(assay, "per-hexamer library depth min/median/max", depth.min(),np.median(depth),depth.max())
    return result, separate


def summarize_quartets(scope, assay, values, series, direction, order):
    for label, v in series.items():
        for core in ["all", "ACGA", "CCGA", "CCGT"]:
            idx = [i for i,s in enumerate(order)
                   if direction[i]==1 and (core=="all" or s[1:5]==core)]
            yield dict(scope=scope, assay=assay, libraries=label, quartet=core, n=len(idx),
                       positive=int((v[idx]>0).sum()), mean_pp_h=v[idx].mean(),
                       median_pp_h=np.median(v[idx]), min_pp_h=v[idx].min(), max_pp_h=v[idx].max())


def run(args):
    args.out.mkdir(parents=True, exist_ok=False)
    counts = pd.read_csv(args.counts,sep="\t")
    panel = pd.read_csv(args.panel,sep="\t").set_index("hexamer").sort_index()
    reference = pd.DataFrame.from_dict(slopes(args.raw),orient="index").reindex(panel.index)
    assert panel.index.size==256 and not reference.isna().any().any()
    assert (counts.calls>=counts.protected).all()
    order = panel.index.to_list()
    rc = np.array([order.index(reverse(k)) for k in order])
    assert all(panel.rc.values==panel.index.values[rc])
    summaries, comparison, pairs, crosscheck = [], [], [], []
    for scope,d in counts.groupby("scope"):
        print(scope)
        out = panel[["rc","mcgw","mcgw_minus_rc","loss_pp_per_h"]].copy()
        out = out.rename(columns={"loss_pp_per_h":"published_WGBS_loss_pp_per_h"})
        out["scope"] = scope
        for assay in UNITS:
            data, separate = scores(d,assay,order)
            for name, values in data.items():
                out[name] = values
            slope = out[f"{assay}_pp_per_h"].values
            gap = slope-slope[rc]
            out[f"{assay}_minus_rc_pp_per_h"] = gap
            split = {label:v-v[rc] for label,v in separate.items()}
            for (label,v),(other,w) in itertools.combinations(split.items(),2):
                if label[0]!=other[0] and label[1]!=other[1]:
                    pairs.append(dict(scope=scope, assay=assay, pair1=label, pair2=other,
                                      r=np.corrcoef(separate[label],separate[other])[0,1],
                                      rc_cosine=cos(v,w)))
            summaries.extend(summarize_quartets(scope,assay,slope,{"mean":gap,**split},
                                               panel.mcgw_minus_rc.values,order))
            if assay=="WGBS":
                for col in ("non_CGI_84","non_CGI_72","ALL_84","ALL_72"):
                    comparison.append(dict(scope=scope,source=col,
                                           **measure(slope,-reference[col].values,rc)))
            else:
                study = out.WGBS_pp_per_h.values
                for label,v in {"mean":slope,**separate}.items():
                    target = measure(v,study,rc)
                    crosscheck.append(dict(scope=scope,libraries=label,
                                           r=target["r"],rc_cosine=target["rc_cosine"]))
        out.to_csv(args.out / (scope+".tsv"),sep="\t",float_format="%.12g")
    for name,records in [("quartets",summaries),("fig6a_checks",comparison),
                         ("disjoint",pairs),("assay_concordance",crosscheck)]:
        frame=pd.DataFrame(records)
        frame.to_csv(args.out/(name+".tsv"),sep="\t",index=False,float_format="%.12g")
        if name=="fig6a_checks":
            print(frame.to_string(index=False))
        if name in ("quartets","assay_concordance"):
            print(frame.query("libraries=='mean'").to_string(index=False))
        if name=="disjoint":
            print(frame.groupby(["scope","assay"])[["r","rc_cosine"]].agg(["min","median","max"]).to_string())


if __name__ == "__main__":
    p=argparse.ArgumentParser(description=__doc__)
    for name in ("counts","panel","raw","out"):
        p.add_argument(name, type=Path)
    print(datetime.now(timezone.utc),platform.python_version(),np.__version__,pd.__version__)
    run(p.parse_args())
    print(datetime.now(timezone.utc),"completed")
