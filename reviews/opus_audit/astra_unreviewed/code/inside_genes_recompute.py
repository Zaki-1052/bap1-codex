# research/reviews/opus_audit/astra_unreviewed/code/inside_genes_recompute.py
"""Blind recomputation of inside_genes within-gene contrasts (L1 + L2 block spot check).
Definitions from inside_genes/README.md and predictions.md:
- nominations: polycomb/results/within_orientation_initial_pairs.tsv.gz (map30, internal, k36,
  sequence, baseline none), 36 assignments, one (high, low) block pair and weight per gene.
- retain genes with >=20 common dyads at every nominated block and no gap/cre/artifact flag at
  any nominated block (README: 1,352 genes); whole gene dropped otherwise.
- per pool: block mean T/M/H; share = 100 H/(M+H) per block and pool.
- effect per assignment: sum_g w_g [ (mut-ctrl)_high - (mut-ctrl)_low ], w renormalized to 1
  over retained genes; averaged over 4 adult sex-by-batch pool pairs, then over assignments.
"""
import numpy as np, pandas as pd
from scipy import stats
R = "/data2/codex/research/investigations"
OUT = "/data2/codex/research/reviews/opus_audit/astra_unreviewed/results"
p = pd.read_csv(f"{R}/polycomb/results/within_orientation_initial_pairs.tsv.gz", sep="\t")
d = pd.read_parquet(f"{R}/inside_genes/results/dna.parquet")
ADULT = {"b1F": (8, 12), "b1M": (10, 14), "b2F": (9, 13), "b2M": (11, 15)}
P12 = {"s1F": (0, 4), "s1M": (2, 6), "s2F": (1, 5), "s2M": (3, 7)}
for key in ["block", "ordinal"]:
    m = p.merge(d[["id", key, "internal"]].rename(columns={key: "high", "internal": "int_h"}), on=["id", "high"], how="left")
    print(key, "fraction of high nominations matching an internal block:", round(m.int_h.fillna(False).mean(), 4))
KEY = "block"
for f in ["T", "M", "H"]:
    pass
d = d.set_index(["id", KEY])
# share per pool
for i in range(16):
    d[f"S{i}"] = 100 * d[f"H{i}"] / (d[f"M{i}"] + d[f"H{i}"])
ok = (d.n >= 20) & ~d.gap & ~d.cre & ~d.artifact
p["ok_h"] = ok.reindex(list(zip(p.id, p.high))).fillna(False).values
p["ok_l"] = ok.reindex(list(zip(p.id, p.low))).fillna(False).values
gene_ok = p.groupby("id").apply(lambda g: bool((g.ok_h & g.ok_l).all()), include_groups=False)
keep = gene_ok[gene_ok].index
print("eligible genes", p.id.nunique(), "retained", len(keep))
q = p[p.id.isin(keep)].copy()
w_full = p.groupby("split").weight.sum()
q["w"] = q.weight / q.groupby("split").weight.transform("sum")
retained_weight = (p[p.id.isin(keep)].groupby("split").weight.sum() / w_full).mean()
print("mean retained weight fraction", round(retained_weight, 4))
H = d.loc[list(zip(q.id, q.high))].reset_index(drop=True)
L = d.loc[list(zip(q.id, q.low))].reset_index(drop=True)
q = q.reset_index(drop=True)
q["chrom"] = H.chrom.values
rows = []
def eff(form, pairs, mask=None):
    """per-split weighted (high-low) of (mut-ctrl), averaged over pool pairs, then splits."""
    per_split = []
    for s, g in q.groupby("split"):
        ww = g.w.values if mask is None else g.w.values * mask[g.index]
        ww = ww / ww.sum()
        vals = [np.sum(ww * ((H.loc[g.index, f"{form}{mu}"] - H.loc[g.index, f"{form}{c}"]) -
                             (L.loc[g.index, f"{form}{mu}"] - L.loc[g.index, f"{form}{c}"])))
                for c, mu in pairs]
        per_split.append(np.mean(vals))
    return np.mean(per_split)
chroms = sorted(q.chrom.unique(), key=lambda c: int(c[3:]))
for form in ["T", "M", "H", "S"]:
    for label, pairs in [("adult", list(ADULT.values())), ("adult_b1", [ADULT["b1F"], ADULT["b1M"]]),
                         ("adult_b2", [ADULT["b2F"], ADULT["b2M"]]), ("P12", list(P12.values()))]:
        est = eff(form, pairs)
        lo = hi = np.nan
        if label == "adult":
            loo = np.array([eff(form, pairs, (q.chrom.values != c).astype(float)) for c in chroms])
            n = len(loo); se = np.sqrt((n - 1) / n * ((loo - loo.mean()) ** 2).sum())
            t = stats.t.ppf(.975, n - 1); lo, hi = est - t * se, est + t * se
        # high and low arm values (adult)
        rows.append(dict(form=form, set=label, estimate=est, lo=lo, hi=hi))
res = pd.DataFrame(rows)
# per-gene direction counts: average each gene's adult (high-low) contrast over its assignments
g_rows = []
for form in ["T", "M", "H", "S"]:
    pairs = list(ADULT.values())
    v = np.mean([(H[f"{form}{mu}"] - H[f"{form}{c}"]) - (L[f"{form}{mu}"] - L[f"{form}{c}"]) for c, mu in pairs], axis=0)
    per_gene = pd.Series(v).groupby(q.id).mean()
    g_rows.append(dict(form=form, genes=len(per_gene), positive=int((per_gene > 0).sum()), negative=int((per_gene < 0).sum())))
gcount = pd.DataFrame(g_rows)
# arm levels (adult mutant minus control on high and low sides)
arm = []
for form in ["T", "M", "H", "S"]:
    hi_v = np.mean([np.mean([np.sum(g.w * (H.loc[g.index, f"{form}{mu}"] - H.loc[g.index, f"{form}{c}"])) for c, mu in ADULT.values()]) for s, g in q.groupby("split")])
    lo_v = np.mean([np.mean([np.sum(g.w * (L.loc[g.index, f"{form}{mu}"] - L.loc[g.index, f"{form}{c}"])) for c, mu in ADULT.values()]) for s, g in q.groupby("split")])
    arm.append(dict(form=form, high=hi_v, low=lo_v))
res.to_csv(f"{OUT}/inside_genes_L1.tsv", sep="\t", index=False, float_format="%.5f")
gcount.to_csv(f"{OUT}/inside_genes_gene_counts.tsv", sep="\t", index=False)
print(res.round(4).to_string()); print(gcount.to_string()); print(pd.DataFrame(arm).round(4).to_string())

# --- added after the first run (rerun 19:41:2xZ): gene direction counts with weight-weighted averaging over assignments
g2 = []
for form in ["T", "M", "H", "S"]:
    v = np.mean([(H[f"{form}{mu}"] - H[f"{form}{c}"]) - (L[f"{form}{mu}"] - L[f"{form}{c}"]) for c, mu in ADULT.values()], axis=0)
    t = pd.DataFrame(dict(id=q.id, v=v, w=q.w))
    pg = t.groupby("id").apply(lambda g: np.sum(g.w * g.v) / np.sum(g.w), include_groups=False)
    # alternative: shares computed from gene-averaged H and M rather than block shares
    g2.append(dict(form=form, method="weight_weighted", positive=int((pg > 0).sum()), negative=int((pg < 0).sum())))
print(pd.DataFrame(g2).to_string())
pd.DataFrame(g2).to_csv(f"{OUT}/inside_genes_gene_counts_weighted.tsv", sep="\t", index=False)
