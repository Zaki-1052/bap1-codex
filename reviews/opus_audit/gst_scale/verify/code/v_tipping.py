# research/reviews/opus_audit/gst_scale/verify/code/v_tipping.py
"""Approximate, independent check of the claim that UP >> DOWN survives a per-library scale change
(GS3 / key number 'shift needed to equalise UP and DOWN = -0.26 to -0.35 log2'; percentile 6,725 vs 2,032).

Uses only the lab DiffBind table (no recount, no DESeq2 refit):
  unshrunk log2 fold L = Conc_mut - Conc_ctrl (library-size scale);
  Wald |z| recovered from the two-sided p.value; SE = |L| / |z|;
  a uniform change of scale for mutant libraries shifts every L by delta (mutant size factors x 2^-delta);
  z' = (L + delta) / SE, two-sided p, BH over all windows; UP/DOWN at FDR < 0.05.
This ignores the small change in dispersion and in the MLE vs mean-ratio difference. delta = 0 should
roughly recover the lab counts (7,686 / 1,200 on all chromosomes) as a calibration of the approximation.
Output: verify/results/v_tipping.tsv
"""
from pathlib import Path
import numpy as np, pandas as pd
from scipy.stats import norm

OUT = Path(__file__).resolve().parents[1] / "results"
p = pd.read_csv("/data2/codex/repos/mariner_hi-c/peaks/mecp2/MeCP2_annotated.txt", sep="\t", quoting=3,
                usecols=["seqnames", "Conc_mut", "Conc_ctrl", "Fold", "p.value", "FDR"])
L = (p.Conc_mut - p.Conc_ctrl).to_numpy()
pv = np.clip(p["p.value"].to_numpy(), 1e-300, 1)
z = norm.isf(pv / 2)
ok = (z > 1e-6) & (np.abs(L) > 1e-9)
se = np.where(ok, np.abs(L) / np.where(ok, z, 1), np.nan)
# windows where SE cannot be recovered (p ~ 1 or L ~ 0): use median SE of windows with similar Conc
conc = (p.Conc_mut + p.Conc_ctrl) / 2
bins = pd.qcut(conc, 50, labels=False, duplicates="drop")
med = pd.Series(se).groupby(bins).median()
se = np.where(np.isfinite(se), se, med.reindex(bins).to_numpy())
print("windows", len(p), "SE imputed for", int((~ok).sum()))
lab_up = int(((p.FDR < 0.05) & (p.Fold > 0)).sum()); lab_dn = int(((p.FDR < 0.05) & (p.Fold < 0)).sum())
print("lab UP/DOWN", lab_up, lab_dn)


def bh(pvals):
    n = len(pvals); o = np.argsort(pvals); r = np.empty(n); r[o] = np.arange(1, n + 1)
    q = pvals * n / r
    qs = np.minimum.accumulate(q[o][::-1])[::-1]
    out = np.empty(n); out[o] = np.minimum(qs, 1); return out


rows = []
for d in np.round(np.arange(-0.50, 0.21, 0.01), 2):
    zz = (L + d) / se
    q = bh(2 * norm.sf(np.abs(zz)))
    rows.append(dict(delta=d, UP=int(((q < 0.05) & (zz > 0)).sum()), DOWN=int(((q < 0.05) & (zz < 0)).sum())))
R = pd.DataFrame(rows)
R.to_csv(OUT / "v_tipping.tsv", sep="\t", index=False)
print(R[R.delta.isin([0.0, -0.05, -0.1, -0.11, -0.13, -0.15, -0.2, -0.25, -0.3, -0.35, -0.4])].to_string())
eq = R.iloc[(R.UP - R.DOWN).abs().argsort().iloc[0]]
print("delta where UP ~ DOWN:", eq.delta, int(eq.UP), int(eq.DOWN))
