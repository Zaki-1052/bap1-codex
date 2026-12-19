# research/reviews/opus_audit/offset_consumers/code/q5_geography_ub.py
"""Q5. Astra regulatory_dna/geography.py 'rise' set (FINDINGS.md 'What if both groups gain H2AK119ub?':
-8.62 vs +6.28 points; geography.md: 'both groups have a mean adult relative H2AK119ub increase of 0.406').
Selection: normal-gain windows overlapping an adult DiffBind H2AK119ub gain (ub_gain & ~ub_loss) with
ub_d >= 0.10, where ub_d = mean over libraries of log2(track+1) at +/-500 bp, mutant minus control,
on the lab's percentile-scaled adult H2AK119ub tracks (acquisition/covariates.py lines 77-87).
The threshold is applied to a genotype difference of percentile-scaled tracks, so it is offset-sensitive.
Here ub_d is recomputed after rescaling each library to the geometric-mean autosomal total of the 12 adult
H2AK119ub tracks (depth scale), and window counts, group membership and the unweighted mean adult DNA
effect in each group are compared. The weighted -8.62/+6.28 estimate (held-out screening, calibration
weights) is not rerun here; Astra's raw-count reselection (masking/ubiquitin.md) is the replacement test.
Groups: KR = flag_k4 & flag_ring & ~flag_ac_loss; Ac = flag_ac_loss & ~(flag_k4 & flag_ring)
(regulatory_dna/match.py contrasts()). Normal gain: window in the 'gain11' screen (first assignment).
"""
import numpy as np, pandas as pd, json
from pathlib import Path
from datetime import datetime, timezone
HERE = Path(__file__).resolve().parents[1]
ACQ = Path("/data2/codex/work/retained/acquisition")
print("start", datetime.now(timezone.utc).isoformat(), flush=True)
cols = ["chrom", "start", "ub_gain", "ub_loss", "flag_k4", "flag_ring", "flag_ac_loss", "lab_adult_ub_near_ctrl",
        "lab_adult_ub_near_mut", "lab_adult_ub_near_d", "ub_d", "gain11", "gain12", "gain21", "gain22",
        "total_adult11", "total_adult12", "total_adult21", "total_adult22"]
x = pd.read_parquet(ACQ / "full_panel.parquet", columns=cols)
src = pd.read_csv("/data2/codex/research/investigations/acquisition/results/covariate_sources.tsv", sep="\t", dtype={"batch": str})
ub = src[(src.stage == "adult") & (src.mark == "ub")].reset_index(drop=True)
T = pd.read_csv(HERE / "results/track_totals.tsv", sep="\t").set_index("track").autosomal_total
tot = T[ub.track]
g = np.exp(np.log(tot).mean())
near = {}
for t in ub.track:
    v = np.load(ACQ / "covariates" / f"{t}.npy")
    assert v.shape == (len(x), 3), (t, v.shape)
    near[t] = v[:, 1].astype(float)  # columns tile/near/flank -> near = +/-500 bp (score() in covariates.py)
ctrl = ub.track[ub.condition == "ctrl"].tolist(); mut = ub.track[ub.condition == "mut"].tolist()
def d_for(fac):
    c = np.mean([np.log2(near[t] * fac[t] + 1) for t in ctrl], axis=0)
    m = np.mean([np.log2(near[t] * fac[t] + 1) for t in mut], axis=0)
    return c, m, m - c
c0, m0, d0 = d_for({t: 1.0 for t in ub.track})
# reproduction of the stored lab-scale covariate
assert np.allclose(d0, x.lab_adult_ub_near_d.to_numpy(), atol=1e-5) and np.allclose(d0, x.ub_d.to_numpy(), atol=1e-5)
c1, m1, d1 = d_for({t: g / tot[t] for t in ub.track})
kr = (x.flag_k4 & x.flag_ring & ~x.flag_ac_loss).to_numpy()
ac = (x.flag_ac_loss & ~(x.flag_k4 & x.flag_ring)).to_numpy()
peak = (x.ub_gain & ~x.ub_loss).to_numpy()
rows = []
for split in ["11", "12", "21", "22"]:
    normal = x[f"gain{split}"].fillna(False).to_numpy().astype(bool)
    eff = x[f"total_adult{split}"].to_numpy(dtype=float)
    for scale, d in [("lab", d0), ("depth", d1)]:
        for thr in [0.10, 0.25]:
            sel = normal & peak & (d >= thr)
            r = dict(split=split, scale=scale, threshold=thr, n_peak_windows=int((normal & peak).sum()))
            for name, grp in [("KR", kr), ("Ac", ac)]:
                s = sel & grp
                r[f"n_{name}"] = int(s.sum())
                r[f"mean_ub_d_{name}"] = float(np.nanmean(d[s])) if s.any() else np.nan
                r[f"unweighted_total_adult_{name}"] = float(np.nanmean(eff[s])) if s.any() else np.nan
            r["unweighted_KR_minus_Ac"] = r["unweighted_total_adult_KR"] - r["unweighted_total_adult_Ac"]
            # membership change relative to the lab-scale set at the same threshold
            lab_sel = normal & peak & (d0 >= thr)
            r["n_added_vs_lab"] = int((sel & ~lab_sel & (kr | ac)).sum())
            r["n_removed_vs_lab"] = int((lab_sel & ~sel & (kr | ac)).sum())
            rows.append(r)
R = pd.DataFrame(rows)
R.to_csv(HERE / "results/q5_geography_ub.tsv", sep="\t", index=False, float_format="%.5g")
print("adult ub per-library offsets (log2 g/total):", json.dumps({t: round(float(np.log2(g / tot[t])), 4) for t in ub.track}), flush=True)
print("genome-wide mean ub_d over panel: lab", np.nanmean(d0), "depth", np.nanmean(d1), flush=True)
print(R.to_string(), flush=True)
print("end", datetime.now(timezone.utc).isoformat(), flush=True)
