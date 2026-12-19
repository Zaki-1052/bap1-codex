# research/reviews/opus_audit/gst_scale/verify/code/v_young_perm.py
"""Within-batch label permutation for the scale-free UP-window enrichment (GS3), from v_heldout_libraries.tsv.
Statistics: mean(mut) - mean(ctrl) of E_up and of E_up - E_matchedNS for window sets A, B, C, D (v_heldout.py).
Per batch: all assignments with the observed group sizes (P12: 6; P13: 252; 250724: 6).
Stratified young test (added after the first run): P12 x P13 = 6 x 252 = 1,512 joint assignments; statistic =
the mean of the two batch contrasts. Also reports within-group ranges (noise floor) of E_up per batch.
One-sided p = fraction of assignments with statistic >= observed. Output: verify/results/v_young_perm.tsv,
v_young_noise.tsv
"""
from pathlib import Path
from itertools import combinations, product
import numpy as np, pandas as pd

RES = Path(__file__).resolve().parents[1] / "results"
L = pd.read_csv(RES / "v_heldout_libraries.tsv", sep="\t")
STATS = []
for k in ("A", "B", "C", "D"):
    L[f"{k}_up_minus_matched"] = L[f"E_{k}_up"] - L[f"E_{k}_matchedNS"]
    STATS += [f"E_{k}_up", f"{k}_up_minus_matched"]


def all_contrasts(s, stat):
    k = int((s.genotype == "mut").sum()); v = s[stat].to_numpy()
    obs_idx = set(np.where(s.genotype.to_numpy() == "mut")[0])
    vals, obs = [], None
    for c in combinations(range(len(s)), k):
        sel = np.zeros(len(s), bool); sel[list(c)] = True
        d = v[sel].mean() - v[~sel].mean(); vals.append(d)
        if set(c) == obs_idx:
            obs = d
    return np.array(vals), obs


rows = []
per = {}
for grp in ("P12_260404", "P13_260226", "adult_250724"):
    s = L[L.grp == grp].reset_index(drop=True)
    for stat in STATS:
        vals, obs = all_contrasts(s, stat)
        per[(grp, stat)] = (vals, obs)
        rows.append(dict(test=grp, statistic=stat, n_assignments=len(vals), observed=obs,
                         p_one_sided=float((vals >= obs - 1e-12).mean()), min_attainable_p=1 / len(vals)))
for stat in STATS:
    v12, o12 = per[("P12_260404", stat)]; v13, o13 = per[("P13_260226", stat)]
    joint = (v12[:, None] + v13[None, :]).ravel() / 2
    obs = (o12 + o13) / 2
    rows.append(dict(test="young_P12xP13_stratified", statistic=stat, n_assignments=joint.size, observed=obs,
                     p_one_sided=float((joint >= obs - 1e-12).mean()), min_attainable_p=1 / joint.size))
R = pd.DataFrame(rows)
R.to_csv(RES / "v_young_perm.tsv", sep="\t", index=False)
pd.set_option("display.width", 200)
print(R.round(4).to_string())
noise = []
for grp, s in L.groupby("grp"):
    for g, t in s.groupby("genotype"):
        for k in ("A", "B", "C", "D"):
            noise.append(dict(grp=grp, genotype=g, set=k, n=len(t), E_up_min=t[f"E_{k}_up"].min(), E_up_max=t[f"E_{k}_up"].max(),
                              range=t[f"E_{k}_up"].max() - t[f"E_{k}_up"].min()))
N = pd.DataFrame(noise); N.to_csv(RES / "v_young_noise.tsv", sep="\t", index=False)
print(N[N.set == "D"].round(3).to_string())
