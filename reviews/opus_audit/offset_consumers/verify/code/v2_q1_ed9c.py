# research/reviews/opus_audit/offset_consumers/verify/code/v2_q1_ed9c.py
"""Independent check of finding OC-Q1 (Astra nuclear/timing.md line 55, ED9c Etv1 site sets).

Different route from the auditor: interval means are read directly from the original adult bigWigs
(pyBigWig stats type='sum', exact=True, divided by interval width; missing bases count as zero),
not from Astra's site_values.tsv.gz. Totals for rescaling come from this verification's own
v1_totals.tsv (bigWig sums), not the auditor's track_totals.tsv.

Statistics (as in nuclear/phenotypes.py raw_effects and measurement):
  per site: log2((mean_mut + .25)/(mean_ctrl + .25)); count < 0
  per library: mean over sites of library signal; effect = mean log2(mut libs) - mean log2(ctrl libs)
Scales:
  lab        : tracks as plotted (percentile rule)
  depth_lib  : every library rescaled to the geometric-mean autosomal total of its mark set
  const_pair : mutant libraries only divided by 2^(mean of date-paired factors); controls untouched
Also compares interval means with Astra's site_values columns (agreement check).
"""
import numpy as np, pandas as pd, pyBigWig
from pathlib import Path
from datetime import datetime, timezone

HERE = Path(__file__).resolve().parents[1]
NUC = Path("/data2/codex/research/investigations/nuclear/results")
print("start", datetime.now(timezone.utc).isoformat(), flush=True)
loci = pd.read_csv(NUC / "etv_ac_loci.tsv.gz", sep="\t")
loci = loci[loci.clean & loci.autosomal].reset_index(drop=True)
print(loci.groupby("direction").size().to_string(), flush=True)
T = pd.read_csv(HERE / "results/v1_totals.tsv", sep="\t", dtype={"replicate": str})
F = pd.read_csv(HERE / "results/v1_factors.tsv", sep="\t")
A = T[T.replicate != "merged"].set_index("track")
vals = {}
for mark in ["ac", "ub"]:
    for tr, r in A[A.mark == mark].iterrows():
        b = pyBigWig.open(r.path)
        v = np.array([b.stats(c, int(s), int(e), type="sum", exact=True)[0] or 0.0
                      for c, s, e in zip(loci.chrom, loci.start, loci.end)]) / (loci.end - loci.start).to_numpy()
        b.close()
        vals[tr] = v
V = pd.DataFrame(vals)
# agreement with Astra's binned interval means
sv = pd.read_csv(NUC / "site_values.tsv.gz", sep="\t")
sv = sv[sv.panel.eq("etv_ac")].set_index(["chrom", "start", "end"])
key = pd.MultiIndex.from_frame(loci[["chrom", "start", "end"]])
agree = []
for tr in V.columns:
    a = sv.loc[key, tr].to_numpy(float)
    rel = np.abs(V[tr].to_numpy() - a) / np.maximum(1e-9, np.abs(a))
    agree.append(dict(track=tr, n=len(a), max_abs_diff=float(np.max(np.abs(V[tr].to_numpy() - a))),
                      median_rel_diff=float(np.median(rel)), corr=float(np.corrcoef(V[tr], a)[0, 1])))
AG = pd.DataFrame(agree); AG.to_csv(HERE / "results/v2_q1_agreement.tsv", sep="\t", index=False, float_format="%.6g")
print(AG.to_string(), flush=True)

rows = []
for mark in ["ac", "ub"]:
    tr = A[A.mark == mark]
    ctrl = tr.index[tr.condition == "ctrl"].tolist(); mut = tr.index[tr.condition == "mut"].tolist()
    tot = tr.autosomal_total
    g = np.exp(np.log(tot).mean())
    pair = F.loc[(F.set == mark) & (F.pair == "mean_of_date_pairs"), "log2_factor"].item()
    scales = {"lab": pd.Series(1.0, index=tr.index), "depth_lib": g / tot,
              "const_pair": pd.Series([2 ** -pair if c in mut else 1.0 for c in tr.index], index=tr.index)}
    for scale, f in scales.items():
        for direction in ["loss", "gain"]:
            s = (loci.direction == direction).to_numpy()
            X = V.loc[s, ctrl + mut] * f[ctrl + mut].to_numpy()
            site = np.log2((X[mut].mean(axis=1) + .25) / (X[ctrl].mean(axis=1) + .25))
            lib = np.log2(X.mean(axis=0))
            rows.append(dict(mark=mark, scale=scale, direction=direction, n=int(s.sum()),
                             n_negative=int((site < 0).sum()), n_positive=int((site > 0).sum()),
                             signal_effect=float(lib[mut].mean() - lib[ctrl].mean()),
                             factor_used=float(pair) if scale == "const_pair" else np.nan))
R = pd.DataFrame(rows)
for (m, sc), s in R.groupby(["mark", "scale"]):
    v = s.set_index("direction").signal_effect
    R.loc[s.index, "loss_minus_gain"] = v["loss"] - v["gain"]
R.to_csv(HERE / "results/v2_q1_ed9c.tsv", sep="\t", index=False, float_format="%.5f")
print(R.to_string(), flush=True)
print("end", datetime.now(timezone.utc).isoformat(), flush=True)
