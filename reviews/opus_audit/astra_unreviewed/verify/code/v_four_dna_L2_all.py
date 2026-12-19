# research/reviews/opus_audit/astra_unreviewed/verify/code/v_four_dna_L2_all.py
"""Verifier's independent recomputation of the four_dna concordant adult 5hmCG headline (+1.12).

Route differs from the auditor's: window means are rebuilt from integer evoC counts on ALL
autosomes (the auditor's L2 covered chr18-19 only; its L1 used the study's four_dna.parquet).
Only the study's saved landmark weights (main_dna_weights.parquet, main_original_weights.parquet)
and the landmark centers (polycomb/results/methyl_keys_main.tsv) are taken from the study.

Definitions (four_dna/methods.md): common dyads = plus-strand CpG with num_modC+num_C > 0 in all
16 pools; T = num_modC, M = num_mC, H = num_hmC, each 100 x / (num_modC + num_C); average the
dyads in [center-2000, center+2001). Arms weighted with saved weights (renormalised to the kept
windows). DNA scheme: train-1 weights evaluated in adult batch 2 (offsets 9/13 F, 11/15 M), train-2
weights evaluated in batch 1 (8/12 F, 10/14 M); headline = mean of the four differences.
Concordant = highM_highK - lowM_lowK. Interval: delete-one-autosome jackknife, t(18).
"""
import sys, time, numpy as np, pandas as pd
from scipy import stats

R = "/data2/codex/research/investigations"
W = "/data2/codex/work/retained"
OUT = "/data2/codex/research/reviews/opus_audit/astra_unreviewed/verify/results"
ARMS = ["lowM_lowK", "lowM_highK", "highM_lowK", "highM_highK"]
print("start", time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()), flush=True)

lib = pd.read_csv(f"{R}/acquisition/results/libraries.tsv", sep="\t").sort_values("offset")
order = list(lib.sample_id)
keys = pd.read_csv(f"{R}/polycomb/results/methyl_keys_main.tsv", sep="\t")
assert len(keys) == 4752 and keys.landmark.is_unique

rows = []
for chrom in [f"chr{i}" for i in range(1, 20)]:
    pos = np.load(f"{W}/cg/{chrom}.npz")["pos"]
    raw = {}
    for stage in ("adult", "P12"):
        z = np.load(f"{W}/quant/{stage}/{chrom}.npz")
        assert list(z["fields"]) == ["num_mC", "num_hmC", "num_modC", "num_C", "num_total"]
        assert z["raw"].shape[0] == len(pos)
        for i, s in enumerate(z["sample_id"]):
            raw[str(s)] = z["raw"][:, i, :]
    arr = np.stack([raw[s] for s in order], axis=1).astype(np.int64)  # n x 16 x 5
    den = arr[:, :, 2] + arr[:, :, 3]
    common = (den > 0).all(axis=1)
    cpos = pos[common]
    d = den[common].astype(float)
    T = 100 * arr[common, :, 2] / d
    M = 100 * arr[common, :, 0] / d
    H = 100 * arr[common, :, 1] / d
    # prefix sums for fast window means
    cT = np.vstack([np.zeros((1, 16)), np.cumsum(T, 0)])
    cM = np.vstack([np.zeros((1, 16)), np.cumsum(M, 0)])
    cH = np.vstack([np.zeros((1, 16)), np.cumsum(H, 0)])
    k = keys[keys.chrom == chrom]
    lo = np.searchsorted(cpos, k.center.values - 2000, side="left")
    hi = np.searchsorted(cpos, k.center.values + 2001, side="left")
    for lm, a, b in zip(k.landmark.values, lo, hi):
        n = b - a
        rec = {"landmark": lm, "chrom": chrom, "n": n}
        for nm, c in (("T", cT), ("M", cM), ("H", cH)):
            v = (c[b] - c[a]) / n if n > 0 else np.full(16, np.nan)
            for j in range(16):
                rec[f"{nm}{j}"] = v[j]
        rows.append(rec)
    print(chrom, len(k), int(common.sum()), flush=True)

win = pd.DataFrame(rows).set_index("landmark").loc[keys.landmark]
win.to_csv(f"{OUT}/four_dna_windows_L2_all.tsv.gz", sep="\t")
print("windows with zero common dyads:", int((win.n == 0).sum()))

# compare with the study's window table (scope == window)
four = pd.read_parquet(f"{R}/inside_genes/results/four_dna.parquet")
ref = four[four.scope == "window"].set_index("landmark").loc[win.index]
mx = 0.0
for nm in "TMH":
    cols = [f"{nm}{j}" for j in range(16)]
    diff = np.nanmax(np.abs(win[cols].values - ref[cols].values.astype(float)))
    mx = max(mx, diff)
print("max abs diff vs study window means (all autosomes):", mx, "; n equal:", (win.n.values == ref.n.values).mean())

ADULT_EVAL = {1: [(9, 13), (11, 15)], 2: [(8, 12), (10, 14)]}   # train t -> evaluated pairs
ADULT_ALL = [(8, 12), (10, 14), (9, 13), (11, 15)]
P12_EVAL = {1: [(1, 5), (3, 7)], 2: [(0, 4), (2, 6)]}


def arm_mean(w, vals, keep):
    ww = w * keep * np.isfinite(vals)
    return np.nansum(ww * np.nan_to_num(vals)) / ww.sum()


def estimate(form, wtab, scheme, age, keep):
    diffs = []
    for t in ((1, 2) if scheme == "dna" else (1,)):
        w = wtab[wtab.train == t].set_index("landmark").loc[win.index]
        pairs = (ADULT_EVAL[t] if age == "adult" else P12_EVAL[t]) if scheme == "dna" else \
                (ADULT_ALL if age == "adult" else [(0, 4), (2, 6), (1, 5), (3, 7)])
        for c, m in pairs:
            dv = win[f"{form}{m}"].values - win[f"{form}{c}"].values
            a = {arm: arm_mean(w[arm].values, dv, keep) for arm in ARMS}
            diffs.append(((t, c, m), a["highM_highK"] - a["lowM_lowK"]))
    return diffs


out = []
chroms = [f"chr{i}" for i in range(1, 20)]
for scheme, fn in (("dna", "main_dna_weights.parquet"), ("original", "main_original_weights.parquet")):
    wt = pd.read_parquet(f"{R}/four_dna/results/{fn}")
    wt = wt[wt.policy == "all"]
    for age in ("adult", "P12"):
        for form in "TMH":
            full = estimate(form, wt, scheme, age, np.ones(len(win)))
            est = np.mean([x[1] for x in full])
            loo = np.array([np.mean([x[1] for x in estimate(form, wt, scheme, age, (win.chrom.values != c).astype(float))]) for c in chroms])
            se = np.sqrt((len(loo) - 1) / len(loo) * np.sum((loo - loo.mean()) ** 2))
            q = stats.t.ppf(0.975, 18)
            rec = dict(scheme=scheme, age=age, form=form, contrast="concordant", estimate=est, lo=est - q * se, hi=est + q * se)
            for (t, c, m), v in full:
                rec[f"pool_{c}_{m}"] = v
            out.append(rec)
            print(rec, flush=True)
pd.DataFrame(out).to_csv(f"{OUT}/four_dna_concordant_L2_all.tsv", sep="\t", index=False)
print("end", time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()))
