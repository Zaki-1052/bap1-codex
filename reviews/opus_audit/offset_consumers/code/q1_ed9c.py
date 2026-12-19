# research/reviews/opus_audit/offset_consumers/code/q1_ed9c.py
"""Q1. Astra nuclear/timing.md, Etv1-sensitive H3K27ac sites (Zhao ED9c, 559 loss / 496 gain):
'Bap1 H3K27ac decreases at 390/559 and 338/496 sites; ratio of mean signals -0.370 and -0.478 log2;
direct difference +0.109; adult H2AK119ub +0.209 and +0.213.'

These use Astra's percentile-normalized track means per site (nuclear/results/site_values.tsv.gz,
produced by nuclear/intervals.py from code/core/measure.py on the lab tracks).
Here: (a) reproduce the reported numbers on the lab scale; (b) remove each library's scale by
rescaling it to the geometric-mean autosomal total of its mark/stage set (depth scale; see
track_totals.py) and recompute.
Statistics reproduced exactly as in nuclear/phenotypes.py:
  per-site: log2((mean_mut + .25)/(mean_ctrl + .25)), count < 0
  per-library 'signal' method: log2(mean over sites of library signal), effect = mean(mut) - mean(ctrl)
"""
import numpy as np, pandas as pd
from pathlib import Path
from datetime import datetime, timezone
HERE = Path(__file__).resolve().parents[1]
NUC = Path("/data2/codex/research/investigations/nuclear/results")
print("start", datetime.now(timezone.utc).isoformat(), flush=True)
x = pd.read_csv(NUC / "site_values.tsv.gz", sep="\t")
loci = pd.read_csv(NUC / "etv_ac_loci.tsv.gz", sep="\t")
loci["source_index"] = loci.index
d = x[x.panel.eq("etv_ac")].merge(loci[["source_index", "chrom", "start", "end", "direction", "clean"]],
                                    on=["source_index", "chrom", "start", "end"], how="left", validate="one_to_one",
                                    suffixes=("", "_l"))
assert d.direction.notna().all()
d = d[d.clean]
T = pd.read_csv(HERE / "results/track_totals.tsv", sep="\t").set_index("track")
rows = []
for stage, mark in [("adult", "ac"), ("adult", "ub"), ("P12", "ac"), ("P12", "ub"), ("adult", "me3"), ("adult", "atac")]:
    cols = [c for c in d.columns if c.startswith(f"{stage}_{mark}_")]
    ctrl = [c for c in cols if "_ctrl_" in c]; mut = [c for c in cols if "_mut_" in c]
    tot = T.loc[cols, "autosomal_total"]
    g = np.exp(np.log(tot).mean())
    fac = g / tot  # per-library factor to equal autosomal totals (depth scale)
    for scale in ["lab", "depth"]:
        f = fac if scale == "depth" else pd.Series(1.0, index=cols)
        for direction in ["loss", "gain"]:
            s = d[d.direction.eq(direction)]
            a = (s[mut] * f[mut].values).mean(axis=1)
            b = (s[ctrl] * f[ctrl].values).mean(axis=1)
            site = np.log2((a + .25) / (b + .25))
            lib = np.log2((s[cols] * f.values).mean(axis=0))
            eff = lib[mut].mean() - lib[ctrl].mean()
            rows.append(dict(stage=stage, mark=mark, scale=scale, direction=direction, n=len(s),
                             n_negative=int((site < 0).sum()), n_positive=int((site > 0).sum()),
                             median_site_log2=float(site.median()), signal_effect_log2=float(eff),
                             implied_offset=float(np.log2(tot[mut]).mean() - np.log2(tot[ctrl]).mean())))
R = pd.DataFrame(rows)
# direct difference loss - gain for the signal method
for (stage, mark, scale), s in R.groupby(["stage", "mark", "scale"]):
    v = s.set_index("direction").signal_effect_log2
    R.loc[s.index, "loss_minus_gain"] = v["loss"] - v["gain"]
R.to_csv(HERE / "results/q1_ed9c.tsv", sep="\t", index=False, float_format="%.5g")
print(R.to_string(), flush=True)
print("end", datetime.now(timezone.utc).isoformat(), flush=True)
