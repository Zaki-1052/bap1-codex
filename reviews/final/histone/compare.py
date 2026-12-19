# reviews/final/histone/compare.py
"""Compare prevalence and relative signal for H2AK119ub change at pre-defined developmental loci."""
from pathlib import Path
import sys
import numpy as np
import pandas as pd
from scipy.stats import false_discovery_control, t, spearmanr
import scipy

HERE = Path(__file__).resolve().parent
AUTO = [f"chr{i}" for i in range(1,20)]
BOOT = np.random.default_rng(5901).multinomial(19, np.full(19, 1/19), size=10000)


def read(name):
    return pd.read_table(HERE/name)


def write(frame, name):
    frame.to_csv(HERE/name, sep="\t", index=False, float_format="%.11g", na_rep="NA")


def contrasts(x):
    """The second category includes all other labelled and below-threshold regions except for up vs dn."""
    gain = x.group.eq("up").to_numpy()
    loss = x.group.eq("dn").to_numpy()
    yield "up", gain, ~gain
    yield "dn", loss, ~loss
    yield "up_vs_dn", gain, loss


def populations(x):
    yield "all", np.ones(len(x),bool)
    for key in ["ac_only", "me3_only", "neither"]:
        yield key, x.state.eq(key).to_numpy()
    yield "paired", x.adult_paired.to_numpy()
    yield "no_adult_test", ~x.adult_any.to_numpy()


def cluster(x, columns):
    z = pd.DataFrame(columns).groupby(x.chrom.to_numpy()).sum().reindex(AUTO,fill_value=0).to_numpy()
    return np.vstack([z.sum(0), BOOT @ z]).T


def interval(s):
    assert np.isfinite(s).all()
    return s[0], *np.quantile(s[1:],[.025,.975])


def odds(z):
    a, n, b, m = z
    return np.log2(((a+.5)*(m-b+.5))/((b+.5)*(n-a+.5)))


def hit_tables(x, meta):
    coefficient = x.coefficient.to_numpy()
    eligible = x.eligible.to_numpy()
    hits = x.q.lt(.05).to_numpy()
    up = hits & (coefficient > 0)
    dn = hits & (coefficient < 0)
    assert np.array_equal(up|dn,hits)
    cells, direct, rates = [], [], []
    for scope, ok in populations(x):
        for key in ["up","dn","other"]:
            k = ok & x.group.eq(key).to_numpy()
            sub = k & eligible
            q = coefficient[sub]
            stats = dict(**meta, scope=scope, group=key, n=k.sum(), low=(k&~eligible).sum(), measured=sub.sum(),
                         positive=(q>0).sum(), negative=(q<0).sum(), gain=(k&up).sum(), loss=(k&dn).sum(),
                         unresolved=(sub&~hits).sum(), mean=q.mean(), median=np.median(q),
                         q25=np.quantile(q,.25), q75=np.quantile(q,.75))
            assert stats["gain"]+stats["loss"]+stats["low"]+stats["unresolved"]==stats["n"]
            cells.append(stats)
        estimates = {}
        for key, a, b in contrasts(x):
            a = a & ok & eligible
            b = b & ok & eligible
            for response, j in [("up",up),("dn",dn)]:
                z = cluster(x,dict(i=a&j, n=a, r=b&j, m=b))
                est = odds(z)
                estimates[key,response] = est
                i,n,r,m = map(int, z[:,0])
                level, low, high = interval(est)
                d,l,h = interval(100*(z[0]/z[1]-z[2]/z[3]))
                rates.append(dict(**meta, scope=scope, group=key, response=response,
                             hits=i, n=n, ref_hits=r, ref_n=m, pct=100*i/n, ref_pct=100*r/m,
                             log2OR=level, lo=low, hi=high, diff_pp=d, diff_lo=l, diff_hi=h))
        d,l,h = interval(estimates["up","up"]-estimates["dn","dn"])
        direct.append(dict(**meta, scope=scope, gain_log2OR_minus_loss_log2OR=d, lo=l, hi=h))
    return cells, rates, direct


def overlap_weights(x,a,b,fields):
    """Give the two groups the same stratum distribution proportional to n1*n2/(n1+n2)."""
    if not fields:
        return a/a.sum(), b/b.sum()
    codes = x.groupby(fields, observed=True, sort=False).ngroup().to_numpy()
    assert np.isfinite(codes).all()
    na = np.bincount(codes,weights=a)[codes]
    nb = np.bincount(codes,weights=b)[codes]
    both = na+nb
    wa = a*nb/np.maximum(1,both)
    wb = b*na/np.maximum(1,both)
    assert np.isclose(wa.sum(), wb.sum()) and wa.sum()>0
    wa, wb = wa/wa.sum(), wb/wb.sum()
    np.testing.assert_allclose(np.bincount(codes,weights=wa),np.bincount(codes,weights=wb),atol=1e-12)
    return wa,wb


def read_profiles(x, libraries, parts):
    x = x.copy()
    x["dp_length"] = np.log2(x.width)
    x["late_density"] = x.Conc_late - x.dp_length
    for n in [10,20]:
        for field in ["dp_length","late_density"]:
            x[field+str(n)] = pd.qcut(x[field],n,labels=False,duplicates="drop")
    x["me3"] = x.state.eq("me3_only").astype(float)
    x["ac"] = x.state.eq("ac_only").astype(float)
    x["adult_window"] = x.adult_any.astype(float)
    col = ["dp_length","late_density","Conc_early","me3","ac","adult_window"]
    metrics = x[col].to_numpy()
    spec = {"none":[], "marks":["state"], "signal_width":["late_density10","dp_length10"],
            "joint":["state","late_density10","dp_length10"],
            "joint_fine":["state","late_density20","dp_length20"],
            "joint_chrom":["chrom","state","late_density10","dp_length10"]}
    effects, samples, balance, coverage = [], [], [], []
    for series,sel in [("lab_six",libraries.reference.eq("lab")),
                       ("lab_three",libraries.reference.eq("lab")&libraries.pair.isin([1,2,6])),
                       ("full_three",libraries.reference.eq("full"))]:
        s = libraries[sel].sort_values(["condition","pair"]).reset_index(drop=True)
        assert s.groupby(["pair","condition"]).size().eq(1).all()
        cpm = 1.e6*x[s["sample"]].to_numpy(float)/s.unique.to_numpy(float)
        log = np.log2(cpm+.25)
        ctrl = s.condition.eq("control").to_numpy()
        assert np.array_equal(s.pair[ctrl].to_numpy(), s.pair[~ctrl].to_numpy())
        delta = log[:,~ctrl] - log[:,ctrl]
        days = s.collection_date[ctrl].to_numpy()
        for scope,ok in populations(x):
            if series!="lab_six" and scope not in ["all","ac_only","me3_only"]:
                continue
            for key,a,b in contrasts(x):
                a,b = a&ok,b&ok
                for scenario,fields in spec.items():
                    if scope!="all" and scenario not in ["none","signal_width"]:
                        continue
                    if series!="lab_six" and scenario not in ["none","joint"]:
                        continue
                    info = dict(**parts, series=series, scope=scope, contrast=key, standardize=scenario)
                    wa,wb = overlap_weights(x,a,b,fields)
                    coverage.append(dict(**info,n=a.sum(),ref_n=b.sum(),used=(wa>0).sum(),ref_used=(wb>0).sum(),
                                   ess=1/(wa@wa),ref_ess=1/(wb@wb)))
                    for field,j,k in zip(col,wa@metrics,wb@metrics):
                        balance.append(dict(**info,field=field,group=j,others=k,difference=j-k))
                    for statistic in ["mean_logCPM","log_mean_CPM"]:
                        if statistic=="mean_logCPM":
                            y,z = wa@log,wb@log
                        else:
                            y,z = np.log2(wa@cpm),np.log2(wb@cpm)
                        for i,r in enumerate(s.itertuples()):
                            samples.append(dict(**info,metric=statistic,sample=r.sample,condition=r.condition,
                                                pair=r.pair,date=r.collection_date,group=y[i],others=z[i],difference=y[i]-z[i]))
                        for arm,g in [("group",y),("others",z),("difference",y-z)]:
                            d = g[~ctrl]-g[ctrl]
                            if statistic=="mean_logCPM":
                                w = wa if arm=="group" else wb if arm=="others" else wa-wb
                                np.testing.assert_allclose(d,w@delta,atol=1.e-10)
                            by_day = pd.Series(d).groupby(days).mean()
                            assert len(by_day)==(4 if series=="lab_six" else 3)
                            half = t.ppf(.975,len(by_day)-1)*by_day.sem()
                            effects.append(dict(**info,metric=statistic,arm=arm,
                                 n_pairs=len(d),n_dates=len(by_day),effect=d.mean(),pair_min=d.min(),pair_max=d.max(),
                                 date_min=by_day.min(),date_max=by_day.max(),date_mean=by_day.mean(),
                                 date_lo=by_day.mean()-half,date_hi=by_day.mean()+half))
    return effects,samples,balance,coverage


def main():
    print(sys.version, pd.__version__, np.__version__, scipy.__version__)
    test = read("tests.tsv.gz")
    pairs = read("paired.tsv.gz")
    counts = read("counts.tsv.gz")
    libraries = read("libraries.tsv")
    assert len(pairs)==40283 and pairs.adult_paired.sum()==26152
    assert pairs.adult_any.sum()==28796
    valid = counts.merge(pairs,on=["dev_id","state","group"],validate="m:1")
    assert len(valid)==len(counts)
    out = {n:[] for n in ["directions","enrichment","direct","signal","samples","balance","coverage"]}
    for reg,df in valid.groupby("region"):
        for method,z in test[test.region==reg].groupby("method"):
            x = df.merge(z,on=["dev_id","region"],validate="1:1")
            assert len(x)==len(z)==len(df)
            e = x.eligible.to_numpy()
            assert np.array_equal(e,x.q.notna())
            np.testing.assert_allclose(false_discovery_control(x.loc[e,"p"]),x.loc[e,"q"],atol=1e-12)
            print(reg, method, "overlapping adult peak and new estimate rank correlation",
                  spearmanr(x.coefficient,x.pair_logFC,nan_policy="omit"))
            for name,values in zip(["directions","enrichment","direct"],
                                   hit_tables(x, dict(region=reg, norm=method))):
                out[name].extend(values)
        for name,values in zip(["signal","samples","balance","coverage"],
                               read_profiles(df,libraries,dict(region=reg))):
            out[name].extend(values)
    for name,v in out.items():
        z = pd.DataFrame(v)
        assert np.isfinite(z.select_dtypes(include="number")).all().all(), name
        write(z,name+".tsv")
        print(name,len(z))
        if name=="enrichment":
            print(z.loc[z.group.eq(z.response)&z.scope.isin(["all","me3_only","ac_only","no_adult_test"])].round(3).to_string(index=False))
        if name=="signal":
            print(z.query("series=='lab_six' and scope=='all' and metric=='mean_logCPM' and arm=='difference'").round(3).to_string(index=False))
    print("PASS")


if __name__=="__main__":
    main()
