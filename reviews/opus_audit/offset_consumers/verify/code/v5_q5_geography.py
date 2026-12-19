# research/reviews/opus_audit/offset_consumers/verify/code/v5_q5_geography.py
"""Independent check of finding OC-Q5 (Astra regulatory_dna/geography.py 'rise' set, ub_d >= 0.10).

1. Rebuild ub_d (mean log2(near+1) mut - ctrl) from Astra's per-track 'near' covariate arrays and check it
   equals the stored panel column; then rescale each library to the geometric-mean autosomal total using this
   verification's own bigWig totals (v1_totals.tsv) and recount KR / Ac windows meeting the 0.10 rule.
2. Using Astra's stored balancing weights (upward_ub_weights.tsv.gz, rise/Ub, 8 assignments), reproduce the
   reported weighted arm means (T -8.62 / +6.28; ub_d 0.406) as plain weighted means averaged over
   assignments, then compute the same weighted mean of depth-scale ub_d (weights NOT re-fitted), to show how
   the reported '0.406' reads on the depth scale.
3. Unweighted adult T effect of windows newly admitted on the depth scale, by group and assignment.
No Astra code is imported or run; nothing is written outside this verify folder.
"""
import numpy as np, pandas as pd
from pathlib import Path
from datetime import datetime, timezone
HERE = Path(__file__).resolve().parents[1]
ACQ = Path("/data2/codex/work/retained/acquisition")
RD = Path("/data2/codex/research/investigations/regulatory_dna/results")
print("start", datetime.now(timezone.utc).isoformat(), flush=True)
cols = ["chrom", "start", "ub_gain", "ub_loss", "flag_k4", "flag_ring", "flag_ac_loss", "ub_d",
        "gain11", "gain12", "gain21", "gain22", "total_adult11", "total_adult12", "total_adult21", "total_adult22"]
x = pd.read_parquet(ACQ / "full_panel.parquet", columns=cols)
src = pd.read_csv("/data2/codex/research/investigations/acquisition/results/covariate_sources.tsv", sep="\t", dtype=str)
ub = src[(src.stage == "adult") & (src.mark == "ub")].reset_index(drop=True)
T = pd.read_csv(HERE / "results/v1_totals.tsv", sep="\t", dtype={"replicate": str}).set_index("track")
tot = T.loc[ub.track, "autosomal_total"].astype(float)
g = np.exp(np.log(tot).mean())
near = {t: np.load(ACQ / "covariates" / f"{t}.npy")[:, 1].astype(float) for t in ub.track}
ctrl = ub.track[ub.condition == "ctrl"].tolist(); mut = ub.track[ub.condition == "mut"].tolist()
assert len(ctrl) == 6 and len(mut) == 6
def ubd(f):
    return (np.mean([np.log2(near[t] * f[t] + 1) for t in mut], axis=0)
            - np.mean([np.log2(near[t] * f[t] + 1) for t in ctrl], axis=0))
d_lab = ubd({t: 1.0 for t in ub.track})
print("max |rebuilt - stored ub_d|", float(np.nanmax(np.abs(d_lab - x.ub_d.to_numpy()))), flush=True)
d_dep = ubd({t: g / tot[t] for t in ub.track})
kr = (x.flag_k4 & x.flag_ring & ~x.flag_ac_loss).to_numpy(); ac = (x.flag_ac_loss & ~(x.flag_k4 & x.flag_ring)).to_numpy()
peak = (x.ub_gain & ~x.ub_loss).to_numpy()
rows = []
for sp in ["11", "12", "21", "22"]:
    nrm = x[f"gain{sp}"].fillna(False).to_numpy().astype(bool)
    eff = x[f"total_adult{sp}"].to_numpy(float)
    for name, grp in [("KR", kr), ("Ac", ac)]:
        lab = nrm & peak & grp & (d_lab >= .10); dep = nrm & peak & grp & (d_dep >= .10)
        added = dep & ~lab
        rows.append(dict(split=sp, group=name, n_lab=int(lab.sum()), n_depth=int(dep.sum()), n_added=int(added.sum()),
                         n_removed=int((lab & ~dep).sum()), mean_T_lab=float(np.nanmean(eff[lab])),
                         mean_T_added=float(np.nanmean(eff[added])), mean_T_depth=float(np.nanmean(eff[dep])),
                         lab_ub_d_of_added_min=float(np.min(d_lab[added])), lab_ub_d_of_added_max=float(np.max(d_lab[added]))))
R = pd.DataFrame(rows); print(R.to_string(), flush=True)
R.to_csv(HERE / "results/v5_q5_membership.tsv", sep="\t", index=False, float_format="%.4f")
# 2. weights
W = pd.read_csv(RD / "upward_ub_weights.tsv.gz", sep="\t")
W = W[(W.scope == "rise") & (W.model == "Ub")]
ok = (x.chrom.to_numpy()[W.site] == W.chrom.to_numpy()).all() and (x.start.to_numpy()[W.site] == W.start.to_numpy()).all()
print("site index maps to panel rows:", bool(ok), "max |ub_d file - panel|",
      float(np.max(np.abs(W.ub_d.to_numpy() - x.ub_d.to_numpy()[W.site]))), flush=True)
assert ok
W = W.assign(ub_d_depth=d_dep[W.site])
out = []
for key, s in W.groupby(["early", "adult", "test_sex", "arm"]):
    w = s.weight / s.weight.sum()
    out.append(dict(zip(["early", "adult", "test_sex", "arm"], key), n=len(s), T=float((w * s["T"]).sum()),
                    ub_d_lab=float((w * s.ub_d).sum()), ub_d_depth_same_weights=float((w * s.ub_d_depth).sum())))
O = pd.DataFrame(out)
S = O.groupby("arm")[["T", "ub_d_lab", "ub_d_depth_same_weights"]].mean()
print(O.to_string(), flush=True); print(S.to_string(), flush=True)
O.to_csv(HERE / "results/v5_q5_weighted.tsv", sep="\t", index=False, float_format="%.5f")
print("end", datetime.now(timezone.utc).isoformat(), flush=True)
