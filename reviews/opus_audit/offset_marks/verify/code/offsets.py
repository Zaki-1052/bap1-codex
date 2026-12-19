# research/reviews/opus_audit/offset_marks/verify/code/offsets.py
"""Offsets (log2 mean mutant / mean control of track totals) from the verification totals, plus comparison of the
re-implemented float32 totals with Opus's original stored readable_total values (commit 4892769 outputs) and with
Opus's 20:22 float64 rerun.
Usage: python offsets.py  (reads results/totals_*.tsv; writes results/offsets_verify.tsv, results/per_library.tsv and
results/float32_reproduction.tsv)"""
import glob, os
import numpy as np, pandas as pd

HERE = "/data2/codex/research/reviews/opus_audit/offset_marks/verify"
OPUS = "/data2/codex/research/investigations/ub_composition/results/superseded/p99_other_marks.float32_swapped.tsv"  # original 12:18 output (commit 4892769)
OPUS_NEW = "/data2/codex/research/investigations/ub_composition/results/p99_other_marks.tsv"  # rerun 20:22 (commit 7e47aaf)
TOT = ["T_nonN", "T_opusbins64", "T_all", "T_opus_f32"]


def off(df, col):
    c, m = df[df.genotype == "ctrl"][col], df[df.genotype == "mut"][col]
    if len(c) == 0 or len(m) == 0:
        return np.nan
    return float(np.log2(m.mean() / c.mean()))


rows, cmp_rows = [], []
for f in sorted(glob.glob(f"{HERE}/results/totals_*.tsv")):
    s = os.path.basename(f)[7:-4]
    D = pd.read_csv(f, sep="\t", dtype={"batch": str, "batch_alt": str}, keep_default_na=False)
    cols = [c for c in TOT if c in D.columns]
    schemes = [("batch", "batch")]
    if (D.batch_alt != "").any():
        schemes.append(("batch_alt", "batch_alt"))
    for col in cols:
        rows.append(dict(set=s, total=col, scheme="pooled", batch="all", n_ctrl=(D.genotype == "ctrl").sum(),
                         n_mut=(D.genotype == "mut").sum(), log2_offset=off(D, col)))
        for name, bc in schemes:
            per = []
            for b, g in D.groupby(bc):
                o = off(g, col)
                rows.append(dict(set=s, total=col, scheme=name, batch=b, n_ctrl=(g.genotype == "ctrl").sum(),
                                 n_mut=(g.genotype == "mut").sum(), log2_offset=o))
                if not np.isnan(o):
                    per.append(o)
            rows.append(dict(set=s, total=col, scheme=f"{name}_paired_mean", batch="mean", n_ctrl=len(per), n_mut=len(per),
                             log2_offset=float(np.mean(per))))
        if s == "adult_gst16":
            P = D[D.batch != "260404"]
            rows.append(dict(set=s, total=col, scheme="pooled_without_260404", batch="250724+250917",
                             n_ctrl=(P.genotype == "ctrl").sum(), n_mut=(P.genotype == "mut").sum(), log2_offset=off(P, col)))
        # per-library value relative to control mean (log2)
        cm = D[D.genotype == "ctrl"][col].mean()
        for r in D.itertuples():
            cmp_rows.append(dict(set=s, track=r.track, genotype=r.genotype, batch=r.batch, total=col,
                                 value=getattr(r, col), log2_vs_ctrl_mean=float(np.log2(getattr(r, col) / cm))))
O = pd.DataFrame(rows)
O.to_csv(f"{HERE}/results/offsets_verify.tsv", sep="\t", index=False)
C = pd.DataFrame(cmp_rows)
C.to_csv(f"{HERE}/results/per_library.tsv", sep="\t", index=False)
pd.set_option("display.width", 250)
print(O[O.total.isin(["T_nonN", "T_opusbins64", "T_opus_f32"])].round(4).to_string(index=False))

# Compare with Opus's stored totals (float32 path) and the auditor's per-track T_read
opus = pd.read_csv(OPUS, sep="\t")
opus["track"] = opus.track.astype(str)
opus_new = pd.read_csv(OPUS_NEW, sep="\t").set_index("track")
t = []
for f in sorted(glob.glob(f"{HERE}/results/totals_adult_*.tsv")):
    D = pd.read_csv(f, sep="\t", dtype=str, keep_default_na=False)
    if "T_opus_f32" not in D.columns:
        continue
    for r in D.itertuples():
        o = opus[opus.track == r.track]
        if len(o) != 1:
            raise ValueError(r.track)
        t.append(dict(track=r.track, stored_opus=float(o.readable_total.iloc[0]), reimpl_f32=float(r.T_opus_f32),
                      exact_match=float(o.readable_total.iloc[0]) == float(r.T_opus_f32), float64_opusbins=float(r.T_opusbins64),
                      f32_over_f64=float(r.T_opus_f32) / float(r.T_opusbins64),
                      rerun_opus=float(opus_new.loc[r.track, "readable_total"]),
                      rerun_over_f64=float(opus_new.loc[r.track, "readable_total"]) / float(r.T_opusbins64)))
T = pd.DataFrame(t)
T.to_csv(f"{HERE}/results/float32_reproduction.tsv", sep="\t", index=False)
print(T.to_string(index=False))
print("exact matches", int(T.exact_match.sum()), "of", len(T))
