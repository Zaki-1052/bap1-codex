# research/reviews/opus_audit/astra_unreviewed/code/four_dna_recompute.py
"""Blind recomputation of four_dna headline contrasts (audit, L1 + L2 spot check).

Definitions come from four_dna/README.md and methods.md only (see ../definitions.md).
L1: per-landmark pool means in inside_genes/results/four_dna.parquet x saved weights.
L2: recompute window T/M/H means for sampled landmarks from integer evoC counts.
"""
import sys, json, numpy as np, pandas as pd
from scipy import stats

R = "/data2/codex/research/investigations"
W = "/data2/codex/work/retained"
OUT = "/data2/codex/research/reviews/opus_audit/astra_unreviewed/results"
ARMS = ["lowM_lowK", "lowM_highK", "highM_lowK", "highM_highK"]
# pool offsets (acquisition/results/libraries.tsv)
LIB = pd.read_csv(f"{R}/acquisition/results/libraries.tsv", sep="\t")
off = {r.sample_id: r.offset for r in LIB.itertuples()}
# (control, mutant) offsets grouped by evaluation fold
ADULT = {"b1": [(8, 12), (10, 14)], "b2": [(9, 13), (11, 15)]}   # F, M within batch
P12 = {"s1": [(0, 4), (2, 6)], "s2": [(1, 5), (3, 7)]}

def contrasts(arm_means):
    """arm_means: dict arm -> value. Returns concordant/discordant/K/me1 marginals."""
    a = arm_means
    return {
        "concordant": a["highM_highK"] - a["lowM_lowK"],
        "discordant": a["lowM_highK"] - a["highM_lowK"],
        "K_marginal": 0.5 * (a["lowM_highK"] + a["highM_highK"]) - 0.5 * (a["lowM_lowK"] + a["highM_lowK"]),
        "me1_marginal": 0.5 * (a["highM_lowK"] + a["highM_highK"]) - 0.5 * (a["lowM_lowK"] + a["lowM_highK"]),
    }

def weighted_arm(dna, w, form, pairs, keep):
    """mean over pairs of weighted (mut - ctrl) per arm, weights renormalized on keep."""
    res = {}
    for arm in ARMS:
        ww = w[arm].values * keep
        if ww.sum() <= 0:
            res[arm] = np.nan; continue
        ww = ww / ww.sum()
        d = [np.nansum(ww * (dna[f"{form}{m}"].values - dna[f"{form}{c}"].values)) for c, m in pairs]
        res[arm] = np.mean(d)
    return res

def fold_estimates(dna, wtab, form, age, scheme, keep):
    """Return list of per-difference contrast dicts (each sex x fold)."""
    out = []
    if scheme == "original":
        w = wtab[wtab.train == 1].set_index("landmark").loc[dna.landmark]
        folds = ADULT if age == "adult" else P12
        for fold, pairs in folds.items():
            for p in pairs:
                out.append((fold, p, contrasts(weighted_arm(dna, w, form, [p], keep))))
    else:
        # train t balances controls of fold t; evaluate in the other fold
        for t in (1, 2):
            w = wtab[wtab.train == t].set_index("landmark").loc[dna.landmark]
            if age == "adult":
                pairs = ADULT["b2"] if t == 1 else ADULT["b1"]
                fold = "b2" if t == 1 else "b1"
            else:
                pairs = P12["s2"] if t == 1 else P12["s1"]
                fold = "s2" if t == 1 else "s1"
            for p in pairs:
                out.append((fold, p, contrasts(weighted_arm(dna, w, form, [p], keep))))
    return out

def estimate(dna, wtab, form, age, scheme, keep):
    f = fold_estimates(dna, wtab, form, age, scheme, keep)
    keys = f[0][2].keys()
    return {k: np.mean([x[2][k] for x in f]) for k in keys}, f

def jackknife(dna, wtab, form, age, scheme, key):
    chroms = sorted(dna.chrom.unique(), key=lambda c: int(c[3:]))
    full = estimate(dna, wtab, form, age, scheme, np.ones(len(dna)))[0][key]
    loo = []
    for c in chroms:
        keep = (dna.chrom.values != c).astype(float)
        loo.append(estimate(dna, wtab, form, age, scheme, keep)[0][key])
    loo = np.array(loo); n = len(loo)
    se = np.sqrt((n - 1) / n * np.sum((loo - loo.mean()) ** 2))
    t = stats.t.ppf(0.975, n - 1)
    return full, full - t * se, full + t * se

def main():
    four = pd.read_parquet(f"{R}/inside_genes/results/four_dna.parquet")
    rows = []
    for scope, wfile in [("window", "main"), ("distant_body", "remote")]:
        dna = four[four.scope == scope].reset_index(drop=True)
        for scheme in ["original", "dna"]:
            fname = f"{R}/four_dna/results/{wfile}_{scheme}_weights.parquet"
            try:
                wtab = pd.read_parquet(fname)
            except FileNotFoundError:
                continue
            wtab = wtab[wtab.policy == "all"]
            dna_s = dna[dna.landmark.isin(wtab.landmark)].reset_index(drop=True)
            for age in ["adult", "P12"]:
                for form in ["T", "M", "H"]:
                    est, folds = estimate(dna_s, wtab, form, age, scheme, np.ones(len(dna_s)))
                    for key in ["concordant", "discordant", "K_marginal", "me1_marginal"]:
                        if age == "adult" and key in ("concordant", "discordant"):
                            full, lo, hi = jackknife(dna_s, wtab, form, age, scheme, key)
                        else:
                            full, lo, hi = est[key], np.nan, np.nan
                        per = {f"{fold}_{p[0]}_{p[1]}": x[key] for fold, p, x in folds}
                        rows.append(dict(scope=scope, n=len(dna_s), scheme=scheme, age=age, form=form,
                                         contrast=key, estimate=full, lo=lo, hi=hi, **per))
    res = pd.DataFrame(rows)
    res.to_csv(f"{OUT}/four_dna_L1.tsv", sep="\t", index=False, float_format="%.5f")
    pd.set_option("display.width", 250)
    print(res[res.contrast.isin(["concordant", "discordant"])][["scope", "n", "scheme", "age", "form", "contrast", "estimate", "lo", "hi"]].round(3).to_string())
    # fold-level detail for the headline
    h = res[(res.scope == "window") & (res.age == "adult") & (res.form == "H") & (res.contrast == "concordant")]
    print(h.T)

if __name__ == "__main__":
    main()
