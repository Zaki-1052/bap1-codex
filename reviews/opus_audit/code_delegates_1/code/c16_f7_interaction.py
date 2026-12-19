# research/reviews/opus_audit/code_delegates_1/code/c16_f7_interaction.py
"""Audit check C16 (refines C5/F7): the raw in-sample minus out-of-sample contrast mixes peak-source main
effects (a larger single-library peak set shrinks quiet) with outcome-date effects. Fit an additive model
quiet_shift ~ peak_source + outcome_date by least squares on the OUT-OF-SAMPLE cells only, predict the
in-sample (diagonal) cells, and report observed - predicted. A selection bias would make it positive
(control counts conditioned low -> quiet ratio inflated) in the in-sample cells."""
import numpy as np, pandas as pd
r = pd.read_csv("/data2/codex/research/reviews/opus_audit/code_delegates_1/results/c5_quiet_selection_bias.tsv", sep="\t")
r = r[r.relation != "consensus_all6"].reset_index(drop=True)
src = sorted(r.peak_source.unique()); dts = sorted(r.outcome_date.unique())
X = np.zeros((len(r), len(src) + len(dts) - 1))
for i, row in r.iterrows():
    X[i, src.index(row.peak_source)] = 1
    j = dts.index(row.outcome_date)
    if j > 0:
        X[i, len(src) + j - 1] = 1
oos = (r.relation == "out_of_sample").to_numpy()
beta, *_ = np.linalg.lstsq(X[oos], r.quiet_shift.to_numpy()[oos], rcond=None)
r["pred"] = X @ beta
r["resid"] = r.quiet_shift - r.pred
ins = r[~oos]
print(ins[["peak_source", "outcome_date", "quiet_shift", "pred", "resid"]].assign(peak_source=lambda d: d.peak_source.str[:22]).round(4).to_string(index=False))
print("in-sample residuals: mean %.4f, min %.4f, max %.4f (n=%d); out-of-sample residual SD %.4f"
      % (ins.resid.mean(), ins.resid.min(), ins.resid.max(), len(ins), r[oos].resid.std()))
r.to_csv("/data2/codex/research/reviews/opus_audit/code_delegates_1/results/c16_f7_interaction.tsv", sep="\t", index=False)
