# research/reviews/opus_audit/code_delegates_2/code/four_date_intervals.py
"""Uncertainty for the two four-date summaries used in O1.

(a) Spike: per-date mutant - control log2(mouse / E. coli) for adult H2AK119ub (spike/results/expansion/date_differences.tsv).
(b) Share contrast: per-date (me3_only - quiet) for adult H2AK119ub (ub_composition/results/date_effects.tsv), the
    value behind 'cerebellar domains minus quiet -0.001 [-0.053, +0.052] excludes more than one-eighth of the ESC contrast'.
For each: unweighted mean with t(3) 95% interval (as reported), leave-one-date-out means, a precision-weighted mean
(weights n_c*n_m/(n_c+n_m): 0.5 for 1v1 dates, 1 for 2v2 dates) with a t(3) interval from the weighted residuals,
and the exact sign-flip randomization p over the 2^4 = 16 sign assignments (smallest attainable two-sided p = 0.125).
Also (c) the same for the six suffix pairs of (b) as a secondary unit.
"""
import itertools
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

OUT = Path("/data2/codex/research/reviews/opus_audit/code_delegates_2/results")


def summarize(label, x, w):
    x, w = np.asarray(x, float), np.asarray(w, float)
    n = len(x)
    m = x.mean(); sd = x.std(ddof=1); h = stats.t.ppf(0.975, n - 1) * sd / np.sqrt(n)
    wm = (w * x).sum() / w.sum()
    # weighted SE: residual variance per unit weight, divided by total weight
    s2 = (w * (x - wm) ** 2).sum() / (n - 1)
    wse = np.sqrt(s2 / w.sum())
    wh = stats.t.ppf(0.975, n - 1) * wse
    loo = [np.delete(x, i).mean() for i in range(n)]
    flips = [np.mean(np.array(s) * x) for s in itertools.product([1, -1], repeat=n)]
    p_flip = np.mean(np.abs(flips) >= abs(m) - 1e-12)
    return dict(quantity=label, n=n, values=",".join(f"{v:+.4f}" for v in x), mean=m, sd=sd, t_lo=m - h, t_hi=m + h,
                t_p=stats.ttest_1samp(x, 0).pvalue, weighted_mean=wm, weighted_lo=wm - wh, weighted_hi=wm + wh,
                loo_min=min(loo), loo_max=max(loo), signflip_p=p_flip, signflip_floor=2 / 2 ** n)


def main():
    rows = []
    sp = pd.read_csv("/data2/codex/research/investigations/ub_composition/spike/results/expansion/date_differences.tsv", sep="\t")
    for mark, g in sp.groupby("mark"):
        w = g.n_ctrl * g.n_mut / (g.n_ctrl + g.n_mut)
        rows.append(summarize(f"spike {mark}: date mut-ctrl log2(mouse/E.coli)", g.diff_log2_mut_minus_ctrl, w))
    de = pd.read_csv("/data2/codex/research/investigations/ub_composition/results/date_effects.tsv", sep="\t", dtype={"date": str})
    de = de[de["mark"] == "H2AK119ubLate"]
    w = de.n_ctrl * de.n_mut / (de.n_ctrl + de.n_mut)
    rows.append(summarize("shares H2AK119ub: date me3_only - quiet", de.me3_only - de.quiet, w))
    rows.append(summarize("shares H2AK119ub: date active - quiet", de.active - de.quiet, w))
    ls = pd.read_csv("/data2/codex/research/investigations/ub_composition/results/library_shares.tsv", sep="\t", dtype={"date": str})
    ls = ls[ls["mark"] == "H2AK119ubLate"].copy()
    ls["pair"] = ls.date + "_p" + ls.public_name.str[-1]
    pv = []
    for p, g in ls.groupby("pair"):
        c, m = g[g.genotype == "ctrl"].iloc[0], g[g.genotype == "mut"].iloc[0]
        pv.append(np.log2(m.s_me3_only / c.s_me3_only) - np.log2(m.s_quiet / c.s_quiet))
    rows.append(summarize("shares H2AK119ub: suffix pair me3_only - quiet", pv, np.ones(len(pv))))
    D = pd.DataFrame(rows)
    D.to_csv(OUT / "four_date_intervals.tsv", sep="\t", index=False, float_format="%.5g")
    pd.set_option("display.width", 250)
    print(D.round(4).T.to_string())
    esc = np.array([-0.427, -0.452])
    print("ESC H2AK119ub domains-quiet mean", esc.mean().round(4), "one-eighth", (esc.mean() / 8).round(4))


if __name__ == "__main__":
    main()
