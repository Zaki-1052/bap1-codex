# expansion_sensitivity.py: replicate-level spreads and sensitivity of the date-paired genotype contrast.
# Usage: python -I expansion_sensitivity.py <results/expansion dir>
import sys, math, itertools
import numpy as np, pandas as pd
from scipy import stats
O = sys.argv[1]
d = pd.read_csv(f"{O}/per_library_log2.tsv", sep="\t")
d["suffix"] = d["library"].str.extract(r"(\d+)$")[0].astype(int)
d["log2_unique"] = np.log2(d["mouse_pairs_est"] / d["ecoli_unique_masked"])
y = "log2_mouse_over_ecoli"
out = []
# same-genotype replicates sequenced on the same date: SD from duplicate differences, sqrt(sum d^2 / 2k)
for mark, g in d.groupby("mark"):
    diffs = []
    for (dt, gt), h in g.groupby(["collection_date", "genotype"]):
        if len(h) == 2:
            v = h.sort_values("suffix")[y].values; diffs.append(v[1] - v[0])
            out.append(dict(mark=mark, quantity="same-date same-genotype replicate difference",
                            detail=f"{dt} {gt} {'-'.join(h.sort_values('suffix').library.str.replace('Late',''))}", value=v[1] - v[0]))
    diffs = np.array(diffs)
    out.append(dict(mark=mark, quantity="replicate SD from same-date duplicates", detail=f"k={len(diffs)} duplicate pairs",
                    value=math.sqrt((diffs ** 2).sum() / (2 * len(diffs)))))

def pairs_of(g, col=y, drop=()):
    r = []
    for i, h in g.groupby("suffix"):
        if any(l in drop for l in h.library): continue
        c = h[h.genotype == "ctrl"]; m = h[h.genotype == "mut"]
        if len(c) == 1 and len(m) == 1: r.append((i, m[col].iloc[0] - c[col].iloc[0]))
    return r

def summarize(vals):
    v = np.array(vals); n = len(v)
    sd = v.std(ddof=1); se = sd / math.sqrt(n); h = stats.t.ppf(.975, n - 1) * se
    return dict(n=n, mean=v.mean(), sd=sd, lo=v.mean() - h, hi=v.mean() + h, ratio=2 ** v.mean(),
                ratio_lo=2 ** (v.mean() - h), ratio_hi=2 ** (v.mean() + h), p=stats.ttest_1samp(v, 0).pvalue)

sens = []
for mark, g in d.groupby("mark"):
    base = pairs_of(g)
    sens.append(dict(mark=mark, variant="suffix pairs, raw pairs (primary)", **summarize([v for _, v in base])))
    sens.append(dict(mark=mark, variant="suffix pairs, unique fragments", **summarize([v for _, v in pairs_of(g, "log2_unique")])))
    for i, _ in base:
        sens.append(dict(mark=mark, variant=f"leave out pair {i}", **summarize([v for j, v in base if j != i])))
    if mark == "H2AK119ub":
        sens.append(dict(mark=mark, variant="drop pair 3 (Ctrl3 carries Cre DNA)",
                         **summarize([v for _, v in pairs_of(g, drop=("H2AK119ubLateCtrl3",))])))
        # Ctrl3 removed, its date compared as mean(Mut3, Mut4) - Ctrl4
        dates = []
        for dt, h in g.groupby("collection_date"):
            h = h[h.library != "H2AK119ubLateCtrl3"]
            dates.append(h[h.genotype == "mut"][y].mean() - h[h.genotype == "ctrl"][y].mean())
        sens.append(dict(mark=mark, variant="date means, Ctrl3 excluded", **summarize(dates)))
        sens.append(dict(mark=mark, variant="suffix pairs, excluding low-E. coli date 2025-05-14",
                         **summarize([v for i, v in base if i not in (5, 6)])))
pd.DataFrame(out).to_csv(f"{O}/replicate_duplicates.tsv", sep="\t", index=False)
pd.DataFrame(sens).to_csv(f"{O}/pair_sensitivity.tsv", sep="\t", index=False)
pd.set_option("display.width", 250)
print(pd.DataFrame(out).round(4).to_string()); print(pd.DataFrame(sens).round(4).to_string())

# Pairing-agnostic genotype effect: OLS log2(mouse/E. coli) ~ date + genotype within each mark.
fit = []
for mark, g in d.groupby("mark"):
    X = pd.get_dummies(g[["collection_date"]], drop_first=True).astype(float)
    X.insert(0, "icpt", 1.0); X["mut"] = (g["genotype"] == "mut").astype(float).values
    A = X.values; yy = g[y].values
    beta, *_ = np.linalg.lstsq(A, yy, rcond=None)
    resid = yy - A @ beta; df = len(yy) - np.linalg.matrix_rank(A)
    s2 = (resid ** 2).sum() / df
    se = math.sqrt(s2 * np.linalg.inv(A.T @ A)[-1, -1]); b = beta[-1]
    h = stats.t.ppf(.975, df) * se
    fit.append(dict(mark=mark, model="log2 ~ date + genotype (OLS)", genotype_log2=b, se=se, df=df,
                    lo=b - h, hi=b + h, ratio=2 ** b, ratio_lo=2 ** (b - h), ratio_hi=2 ** (b + h),
                    p=2 * stats.t.sf(abs(b / se), df), resid_sd=math.sqrt(s2)))
pd.DataFrame(fit).to_csv(f"{O}/genotype_fit_date_adjusted.tsv", sep="\t", index=False)
print(pd.DataFrame(fit).round(4).to_string())

# Within-date association of E. coli fraction with total mouse depth (both centered on date means).
wd = []
d["lf"] = np.log2(d["ecoli_fraction_of_mouse"]); d["ld"] = np.log10(d["total_mouse_depth_est"])
for lab, g in [("ub+me1 (20)", d), ("ub (12)", d[d.mark == "H2AK119ub"]), ("me1 (8)", d[d.mark == "H3K27me1"])]:
    rf = g.lf - g.groupby("collection_date").lf.transform("mean")
    rd = g.ld - g.groupby("collection_date").ld.transform("mean")
    r = stats.spearmanr(rd, rf)
    wd.append(dict(set=lab, within_date_spearman_rho=r.statistic, p=r.pvalue))
pd.DataFrame(wd).to_csv(f"{O}/fraction_depth_within_date.tsv", sep="\t", index=False)
print(pd.DataFrame(wd).round(4).to_string())
