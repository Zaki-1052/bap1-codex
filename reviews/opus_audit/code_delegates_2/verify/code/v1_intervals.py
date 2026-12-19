# research/reviews/opus_audit/code_delegates_2/verify/code/v1_intervals.py
"""Verifier check of CD2-1 and CD2-2 (intervals by unit), independent of the auditor's code.

Inputs (read-only):
  A  /data2/codex/research/investigations/ub_composition/results/library_shares.tsv   (primary Opus counts)
  B  /data2/codex/research/investigations/ub_composition/verify/library_shares.tsv   (blind interval-arithmetic reimplementation)
  ME3_PATH /data2/codex/research/investigations/ub_composition/other_assays/results/library_shares.tsv (adult H3K27me3)

Contrasts are computed from integer counts (n_*), not from the s_* share columns:
  L = log2(n_me3_only / (n_quiet_inter + n_quiet_genic))    (domains minus quiet; denominator cancels)
  For H3K27me3 domain share: log2(n_me3_only / readable denominator) is needed, which is not in C as a count;
  C has readable_total and s_me3_only, so share = s_me3_only (checked against n_unique for consistency).
Models (statsmodels):
  date-level   : d_j = mean_mut(L) - mean_ctrl(L) within date j; t interval over dates
  library-level: OLS L ~ C(date) + genotype (all libraries)
  pure-error GLS: sigma^2 from within-date same-genotype replicates only; date contrasts weighted 1/var_j
  genotype-specific variances (ctrl and mut pure-error variances separately), Welch-Satterthwaite df
  all 2025-04-01 pairings for H3K27me3 (sign counts).
"""
import itertools
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import statsmodels.formula.api as smf
from scipy import stats

OUT = Path("/data2/codex/research/reviews/opus_audit/code_delegates_2/verify/results")
OUT.mkdir(parents=True, exist_ok=True)
A = "/data2/codex/research/investigations/ub_composition/results/library_shares.tsv"
B = "/data2/codex/research/investigations/ub_composition/verify/library_shares.tsv"
ME3_PATH = "/data2/codex/research/investigations/ub_composition/other_assays/results/library_shares.tsv"
ESC_MEAN = (-0.427 - 0.452) / 2  # esc_control README: H2AK119ub domains minus quiet, two pairs


def date_level(d, y):
    rows = []
    for dt, g in d.groupby("date"):
        rows.append(g.loc[g.genotype == "mut", y].mean() - g.loc[g.genotype == "ctrl", y].mean())
    v = np.array(rows)
    n = len(v)
    m, se = v.mean(), v.std(ddof=1) / np.sqrt(n)
    h = stats.t.ppf(0.975, n - 1) * se
    return dict(model="date-level t", est=m, lo=m - h, hi=m + h, df=n - 1, values=",".join(f"{x:+.4f}" for x in v))


def library_level(d, y):
    f = smf.ols(f"{y} ~ C(date) + C(genotype, Treatment('ctrl'))", data=d).fit()
    k = "C(genotype, Treatment('ctrl'))[T.mut]"
    lo, hi = f.conf_int().loc[k]
    return dict(model="library OLS", est=f.params[k], lo=lo, hi=hi, df=f.df_resid, resid_sd=np.sqrt(f.scale))


def pure_error(d, y, by_genotype=False):
    """Within-date same-genotype replicate variance; date contrasts combined by inverse variance."""
    ss = {"ctrl": 0.0, "mut": 0.0}
    dfs = {"ctrl": 0, "mut": 0}
    for (dt, gt), g in d.groupby(["date", "genotype"]):
        if len(g) > 1:
            ss[gt] += ((g[y] - g[y].mean()) ** 2).sum()
            dfs[gt] += len(g) - 1
    if by_genotype:
        s2 = {gt: ss[gt] / dfs[gt] for gt in ss}
    else:
        pooled = (ss["ctrl"] + ss["mut"]) / (dfs["ctrl"] + dfs["mut"])
        s2 = {"ctrl": pooled, "mut": pooled}
    num, den, var_terms = 0.0, 0.0, []
    for dt, g in d.groupby("date"):
        nc, nm = (g.genotype == "ctrl").sum(), (g.genotype == "mut").sum()
        dj = g.loc[g.genotype == "mut", y].mean() - g.loc[g.genotype == "ctrl", y].mean()
        vj = s2["ctrl"] / nc + s2["mut"] / nm
        num += dj / vj
        den += 1 / vj
        var_terms.append((nc, nm, vj))
    est, var = num / den, 1 / den
    if by_genotype:
        # Welch-Satterthwaite df for var = sum_g a_g * s2_g with a_g = sum_j w_j^2/n_gj / den^2
        w = [1 / vj for (_, _, vj) in var_terms]
        a = {"ctrl": sum(wj ** 2 / nc for wj, (nc, nm, _) in zip(w, var_terms)) / den ** 2,
             "mut": sum(wj ** 2 / nm for wj, (nc, nm, _) in zip(w, var_terms)) / den ** 2}
        df = var ** 2 / sum((a[g] * s2[g]) ** 2 / dfs[g] for g in a)
    else:
        df = dfs["ctrl"] + dfs["mut"]
    h = stats.t.ppf(0.975, df) * np.sqrt(var)
    return dict(model="pure-error GLS" + (" (genotype-specific var)" if by_genotype else ""), est=est,
                lo=est - h, hi=est + h, df=df,
                values=f"sd_ctrl={np.sqrt(s2['ctrl']):.4f};sd_mut={np.sqrt(s2['mut']):.4f};pe_df={dfs['ctrl']}+{dfs['mut']}")


def h2a_table(path, label, name_col):
    d = pd.read_csv(path, sep="\t", dtype={"date": str})
    if "mark" in d.columns:
        d = d[d["mark"] == "H2AK119ubLate"].copy()
    d["L"] = np.log2(d.n_me3_only / (d.n_quiet_inter + d.n_quiet_genic))
    d["name"] = d[name_col]
    rows = []
    for subset, dd in [("all 12", d), ("without Ctrl3", d[~d["name"].str.endswith("Ctrl3")])]:
        for r in [date_level(dd, "L"), library_level(dd, "L"), pure_error(dd, "L"), pure_error(dd, "L", True)]:
            r.update(source=label, subset=subset, quantity="H2AK119ub adult domains - quiet (log2 n_me3_only/n_quiet)")
            r["fraction_of_ESC_at_lower_bound"] = r["lo"] / ESC_MEAN
            rows.append(r)
    per_lib = d[["name", "date", "genotype", "L"]].sort_values(["date", "genotype", "name"])
    return rows, per_lib


def me3_table():
    d = pd.read_csv(ME3_PATH, sep="\t", dtype={"date": str, "pair": str})
    d = d[(d.assay == "H3K27me3_adult") & (d.route == "pairs") & (d.dedup == "unique")].copy()
    assert len(d) == 8, len(d)
    d["share_dom"] = np.log2(d.s_me3_only)
    d["dom_minus_quiet"] = np.log2(d.s_me3_only / d.s_quiet)
    rows = []
    for y, q in [("share_dom", "H3K27me3 adult domain share"), ("dom_minus_quiet", "H3K27me3 adult domains - quiet")]:
        for r in [date_level(d, y), library_level(d, y), pure_error(d, y), pure_error(d, y, True)]:
            r.update(source="other_assays library_shares", subset="all 8", quantity=q)
            rows.append(r)
    # every within-date pairing for the one 2v2 date
    g = d[d.date == "2025-04-01"]
    ctrl = g[g.genotype == "ctrl"].set_index("sample")
    mut = g[g.genotype == "mut"].set_index("sample")
    single = d[d.date != "2025-04-01"]
    prow = []
    for perm in itertools.permutations(mut.index):
        effs = []
        for dt, gg in single.groupby("date"):
            effs.append(("{}".format(dt), gg.loc[gg.genotype == "mut", "share_dom"].iloc[0] - gg.loc[gg.genotype == "ctrl", "share_dom"].iloc[0]))
        for c, m in zip(ctrl.index, perm):
            effs.append((f"{c}-{m}", mut.loc[m, "share_dom"] - ctrl.loc[c, "share_dom"]))
        prow.append(dict(pairing=";".join(f"{c}:{m}" for c, m in zip(ctrl.index, perm)),
                         effects=",".join(f"{k}={v:+.3f}" for k, v in effs),
                         n_negative=sum(v < 0 for _, v in effs), mean=np.mean([v for _, v in effs])))
    return rows, pd.DataFrame(prow), d[["sample", "date", "genotype", "share_dom", "dom_minus_quiet"]]


def main():
    print(pd.Timestamp.utcnow().isoformat(), "start", file=sys.stderr)
    ra, la = h2a_table(A, "primary library_shares (n_* counts)", "public_name")
    rb, lb = h2a_table(B, "blind verify library_shares (n_* counts)", "sample")
    rm, pairings, lm = me3_table()
    T = pd.DataFrame(ra + rb + rm)
    cols = ["quantity", "source", "subset", "model", "est", "lo", "hi", "df", "resid_sd", "values", "fraction_of_ESC_at_lower_bound"]
    T = T[[c for c in cols if c in T.columns]]
    T.to_csv(OUT / "v1_intervals.tsv", sep="\t", index=False, float_format="%.5g")
    pairings.to_csv(OUT / "v1_me3_pairings.tsv", sep="\t", index=False, float_format="%.5g")
    m = la.merge(lb, on=["date", "genotype"], suffixes=("_primary", "_blind"))
    pd.set_option("display.width", 250)
    print(T.round(4).to_string(index=False))
    print(pairings.to_string(index=False))
    print("per-library L (primary):\n", la.round(4).to_string(index=False))
    print("per-library L (blind):\n", lb.round(4).to_string(index=False))
    print("adult H3K27me3:\n", lm.round(4).to_string(index=False))
    print(pd.Timestamp.utcnow().isoformat(), "done", file=sys.stderr)


if __name__ == "__main__":
    main()
