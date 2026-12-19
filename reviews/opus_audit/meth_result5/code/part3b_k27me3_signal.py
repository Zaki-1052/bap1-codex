# research/reviews/opus_audit/meth_result5/code/part3b_k27me3_signal.py
"""Part 3b. Continuous version of the "Polycomb target" definition for the
MeCP2-GST Down claim. Section 63 clustered peaks on Z-scored control signal
from the merged control BigWigs; peak-call overlap may miss broad H3K27me3.
Here every tested GST peak gets the mean control H3K27me3 (and H2AK119ub)
signal over its own interval from the same canonical merged control tracks
(SDSC copies on EC2), and the Down / Up rates are tabulated by decile.
Track scale: merged, lab-normalized control tracks (relative only).
"""
import numpy as np
import pandas as pd
import pyBigWig
from statsmodels.stats.contingency_tables import StratifiedTable
from scipy.stats import fisher_exact

from common import ROOT, STATES, write

BW = {"k27me3_ctrl": ROOT / "repos/sdsc/bigwigs/H3K27me3Ctrl.bw",
      "k119ub_ctrl": ROOT / "repos/sdsc/bigwigs/H2AK119ubCtrl.bw"}
g = pd.read_csv(STATES / "gst_peaks_states.tsv.gz", sep="\t")
for name, path in BW.items():
    bw = pyBigWig.open(str(path))
    chroms = bw.chroms()
    vals = np.full(len(g), np.nan)
    for i, (c, s, e) in enumerate(zip(g.chr, g.start, g.end)):
        if c in chroms:
            # DiffBind 1-based closed -> 0-based half-open
            v = bw.stats(c, int(s) - 1, int(min(e, chroms[c])), type="mean", exact=True)[0]
            vals[i] = 0.0 if v is None else v
    bw.close()
    g[name] = vals
    print(name, "missing", int(np.isnan(vals).sum()))
g = g[g.k27me3_ctrl.notna()].copy()
g["k27me3_decile"] = pd.qcut(g.k27me3_ctrl.rank(method="first"), 10, labels=[f"D{i}" for i in range(1, 11)])
rows = []
for d, t in g.groupby("k27me3_decile", observed=True):
    rows.append({"ctrl_H3K27me3_decile": d, "n": len(t),
                 "k27me3_range": f"{t.k27me3_ctrl.min():.3g}-{t.k27me3_ctrl.max():.3g}",
                 "n_down": int((t.mecp2_class == "MeCP2 Down").sum()),
                 "n_up": int((t.mecp2_class == "MeCP2 Up").sum()),
                 "pct_down": 100 * (t.mecp2_class == "MeCP2 Down").mean(),
                 "pct_up": 100 * (t.mecp2_class == "MeCP2 Up").mean(),
                 "pct_overlapping_H3K27me3_peak": 100 * t.H3K27me3.astype(bool).mean(),
                 "mean_log2_fold": t.Fold.mean(), "median_Conc": t.Conc.median()})
dec = pd.DataFrame(rows)
# Share of all Down peaks falling in each decile
dec["share_of_down_pct"] = 100 * dec.n_down / dec.n_down.sum()
write(dec, "p3b_gst_down_by_ctrl_k27me3_decile.tsv")
print(dec.to_string())

# Top decile of control H3K27me3 versus rest, Down vs below threshold, crude and Conc-stratified
g["top"] = g.k27me3_decile == "D10"
g["conc_decile"] = pd.qcut(g.Conc, 10, labels=False, duplicates="drop")
t = g[g.mecp2_class != "MeCP2 Up"]
case = t.mecp2_class == "MeCP2 Down"
a, b = int((case & t.top).sum()), int((case & ~t.top).sum())
c, d = int((~case & t.top).sum()), int((~case & ~t.top).sum())
orr, p = fisher_exact([[a, b], [c, d]])
tabs = [np.array([[((s.mecp2_class == "MeCP2 Down") & s.top).sum(), ((s.mecp2_class == "MeCP2 Down") & ~s.top).sum()],
                  [((s.mecp2_class != "MeCP2 Down") & s.top).sum(), ((s.mecp2_class != "MeCP2 Down") & ~s.top).sum()]], float) + 0.5
        for _, s in t.groupby("conc_decile")]
mh = StratifiedTable(tabs).oddsratio_pooled
summ = pd.DataFrame([{"comparison": "Down vs below threshold; top ctrl H3K27me3 decile vs rest",
                      "down_top": a, "down_rest": b, "below_top": c, "below_rest": d,
                      "pct_down_in_top_decile": 100 * a / (a + b), "pct_below_in_top_decile": 100 * c / (c + d),
                      "OR_fisher": orr, "p": p, "OR_MH_conc_deciles": mh,
                      "spearman_k27me3_vs_fold_all_peaks": g[["k27me3_ctrl", "Fold"]].corr("spearman").iloc[0, 1]}])
write(summ, "p3b_top_decile_odds.tsv")
print(summ.T.to_string())
g[["chr", "start", "end", "mecp2_class", "Fold", "FDR", "Conc", "chromatin_state",
   "k27me3_ctrl", "k119ub_ctrl"]].to_csv(STATES.parent / "gst_peaks_ctrl_signal.tsv.gz", sep="\t", index=False)
