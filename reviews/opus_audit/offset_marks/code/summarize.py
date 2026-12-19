# research/reviews/opus_audit/offset_marks/code/summarize.py
"""Collect per-set results into p99.tsv and offsets.tsv.

p99.tsv (one row per track and layer):
  layer = plotted (the track people plot / the manifest path) or base (input of the percentile run);
  p99_lab_rule = 99th percentile of the track's 50 bp bins on the audited set's bin set (lab rule);
  set_p99_min/max, set_rel_spread = max/min - 1 over the set's tracks in that layer;
  rule_applied (plotted layer only) = all plotted tracks of the set agree within 1% (rel_spread < 0.01);
  observed_rnorm_over_base = median per-bin ratio plotted/base on autosomal bins with base >= 1;
  implied_z_ref = observed ratio x base p99 (constant across a run if plotted = base x z_ref / z_base).
offsets.tsv (one row per set x layer x scheme x batch):
  log2 of mean(T mut) / mean(T ctrl), T = signal summed over readable autosomal bins (T_read);
  also T_nonN (non-N base weighted) and T_auto (all autosomal bins) versions;
  scheme = 'batch' rows for each pairing batch with both genotypes, 'paired_mean' = mean of the batch
  rows, 'pooled' = all tracks; 'primary_*' variants restrict to manifest role == primary when a set mixes roles;
  'run_*' variants pair adult H2A.Z-family libraries by sequencing run (flowcell) as a sensitivity.
  For layer=base the offset is the depth-normalized (RPKM) residual; percentile_term = plotted - base.
"""
import glob, os, sys
import numpy as np, pandas as pd

# usage: summarize.py <per-set result dir> <sets.tsv> <out p99.tsv> <out offsets.tsv>
d, sets_tsv, out_p99, out_off = sys.argv[1:5]
S = pd.read_csv(sets_tsv, sep="\t", dtype=str).fillna("")
parts, ratios = [], []
for f in sorted(glob.glob(os.path.join(d, "*.tsv"))):
    if f.endswith(".ratio.tsv"):
        ratios.append(pd.read_csv(f, sep="\t"))
    else:
        parts.append(pd.read_csv(f, sep="\t", dtype={"batch": str, "batch_sensitivity": str}))
R = pd.concat(parts, ignore_index=True).rename(columns={"which": "layer"})
R["batch_sensitivity"] = R["batch_sensitivity"].fillna("")
R = R.merge(S[["track", "stage", "mark"]].drop_duplicates("track"), on="track", how="left")
RT = pd.concat(ratios, ignore_index=True) if ratios else pd.DataFrame(columns=["set_id", "track", "ratio_median", "ratio_p001", "ratio_p999", "n_bins_base_ge1"])

# ---- p99 table
g = R.groupby(["set_id", "layer"]).p99_lab_rule
R["set_p99_min"] = g.transform("min"); R["set_p99_max"] = g.transform("max")
R["set_rel_spread"] = R.set_p99_max / R.set_p99_min - 1
R["p99_2dp"] = R.p99_lab_rule.round(2)
P = R.merge(RT[["set_id", "track", "ratio_median", "ratio_p001", "ratio_p999", "n_bins_base_ge1"]], on=["set_id", "track"], how="left")
P.loc[P.layer == "base", ["ratio_median", "ratio_p001", "ratio_p999", "n_bins_base_ge1"]] = np.nan
P = P.rename(columns={"ratio_median": "observed_rnorm_over_base"})
base_p99 = P[P.layer == "base"].set_index(["set_id", "track"]).p99_lab_rule
P["implied_z_ref"] = [r.observed_rnorm_over_base * base_p99.get((r.set_id, r.track), np.nan) if r.layer == "plotted" else np.nan
                      for r in P.itertuples()]
spread = P[P.layer == "plotted"].groupby("set_id").set_rel_spread.first()
P["rule_applied"] = P.set_id.map(lambda s: bool(spread[s] < 0.01))
P["rule_applied"] = P["rule_applied"].astype(object)
P.loc[P.layer == "base", "rule_applied"] = ""
cols = ["set_id", "stage", "mark", "layer", "track", "condition", "batch", "role", "p99_lab_rule", "p99_2dp",
        "set_p99_min", "set_p99_max", "set_rel_spread", "rule_applied", "observed_rnorm_over_base", "ratio_p001",
        "ratio_p999", "implied_z_ref", "n_bins_kept", "T_read", "T_nonN", "T_auto", "T_read_nomask", "path"]
P[cols].sort_values(["set_id", "layer", "condition", "track"]).to_csv(out_p99, sep="\t", index=False)

# ---- offsets
rows = []


def off(sub, key):
    c, m = sub[sub.condition == "ctrl"][key], sub[sub.condition == "mut"][key]
    if len(c) == 0 or len(m) == 0:
        return np.nan, len(c), len(m)
    return np.log2(m.mean() / c.mean()), len(c), len(m)


def add(sid, layer, scheme, batch, sub):
    o, nc, nm = off(sub, "T_read")
    rows.append(dict(set_id=sid, stage=sub.stage.iloc[0], mark=sub.mark.iloc[0], layer=layer, scheme=scheme,
                     batch=batch, n_ctrl=nc, n_mut=nm, log2_offset=o, log2_offset_nonN=off(sub, "T_nonN")[0],
                     log2_offset_allauto=off(sub, "T_auto")[0], log2_offset_nomask=off(sub, "T_read_nomask")[0]))


for (sid, layer), sub in R.groupby(["set_id", "layer"]):
    variants = [("", sub)]
    if set(sub.role) != {"primary"} and (sub.role == "primary").any():
        variants.append(("primary_", sub[sub.role == "primary"]))
    for pre, s2 in variants:
        add(sid, layer, pre + "pooled", "all", s2)
        bl = []
        for b, sb in s2.groupby("batch"):
            if b == "pooled":
                continue
            if (sb.condition == "ctrl").any() and (sb.condition == "mut").any():
                add(sid, layer, pre + "batch", b, sb); bl.append(rows[-1]["log2_offset"])
        if bl:
            rows.append(dict(set_id=sid, stage=s2.stage.iloc[0], mark=s2.mark.iloc[0], layer=layer,
                             scheme=pre + "paired_mean", batch=f"{len(bl)} batches", n_ctrl=np.nan, n_mut=np.nan,
                             log2_offset=float(np.mean(bl))))
    if (sub.batch_sensitivity != "").all():
        bl = []
        for b, sb in sub.groupby("batch_sensitivity"):
            if (sb.condition == "ctrl").any() and (sb.condition == "mut").any():
                add(sid, layer, "run_batch", b, sb); bl.append(rows[-1]["log2_offset"])
        if bl:
            rows.append(dict(set_id=sid, stage=sub.stage.iloc[0], mark=sub.mark.iloc[0], layer=layer,
                             scheme="run_paired_mean", batch=f"{len(bl)} runs", log2_offset=float(np.mean(bl))))
O = pd.DataFrame(rows)
# percentile term = plotted offset - base offset (same scheme and batch)
key = ["set_id", "scheme", "batch"]
b = O[O.layer == "base"].set_index(key).log2_offset
O["percentile_term"] = [r.log2_offset - b.get((r.set_id, r.scheme, r.batch), np.nan) if r.layer == "plotted" else np.nan
                        for r in O.itertuples()]
O.to_csv(out_off, sep="\t", index=False)
pd.set_option("display.width", 250)
print(O[(O.layer == "plotted") & O.scheme.isin(["pooled", "paired_mean", "primary_pooled", "run_paired_mean"])]
      [["set_id", "scheme", "batch", "n_ctrl", "n_mut", "log2_offset", "percentile_term"]].round(3).to_string(index=False))
print(P[P.layer == "plotted"].groupby("set_id").agg(p99_min=("p99_lab_rule", "min"), p99_max=("p99_lab_rule", "max"),
                                                      spread=("set_rel_spread", "first")).round(4).to_string())
