# research/reviews/opus_audit/meth_result5/verify/code/verify_mh_k27.py
"""Count-based (no optimizer) strength adjustment and continuous H3K27me3
check for finding MR5-1 (MeCP2-GST Down vs Polycomb-like chromatin).

* Mantel-Haenszel OR (Down vs below-threshold, Polycomb-like state) over
  deciles of Conc (mutant+control mean, the auditor's choice) and of
  Conc_ctrl (control only). Both are outcome-contaminated in opposite ways;
  reported as a bracket.
* Down rate by decile of mean control H3K27me3 signal over each peak
  (merged control track repos/sdsc/bigwigs/H3K27me3Ctrl.bw), own extraction,
  plus a +-2 kb window sensitivity. Does not depend on reference peak calls.
Usage: python verify_mh_k27.py <verify results dir>
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pyBigWig

RES = Path(sys.argv[1])
REPO = Path("/data2/codex/repos/mariner_hi-c")
g = pd.read_csv(RES / "gst_peak_states_reimplemented.tsv.gz", sep="\t")
raw = pd.read_csv(REPO / "peaks/mecp2/MeCP2_annotated.txt", sep="\t", quoting=3,
                  usecols=["seqnames", "start", "end", "Conc_ctrl"])
assert (raw[["seqnames", "start", "end"]].to_numpy() == g[["seqnames", "start", "end"]].to_numpy()).all()
g["Conc_ctrl"] = raw["Conc_ctrl"].to_numpy()
g["pc"] = g.state.isin(["Repressed_Promoter", "Polycomb", "Bivalent_Promoter"])


def mh(t, strat, flag):
    """Mantel-Haenszel OR for case=Down vs comparator=NS, exposure=flag."""
    num = den = 0.0
    for _, s in t.groupby(strat, observed=True):
        y = s.cls == "Down"; x = s[flag]
        a = (y & x).sum(); b = (y & ~x).sum(); c = (~y & x).sum(); d = (~y & ~x).sum()
        n = a + b + c + d
        num += a * d / n; den += b * c / n
    return num / den


t = g[g.cls.isin(["Down", "NS"])].copy()
for col in ("Conc", "Conc_ctrl"):
    t[f"{col}_dec"] = pd.qcut(t[col].rank(method="first"), 10, labels=False)
    print(f"MH OR over {col} deciles (Down vs NS, Polycomb-like): {mh(t, f'{col}_dec', 'pc'):.3f}")
    # Note: auditor used deciles over all 202,650 peaks; repeat that way too
    g[f"{col}_dec_all"] = pd.qcut(g[col], 10, labels=False, duplicates="drop")
    t[f"{col}_dec_all"] = g.loc[t.index, f"{col}_dec_all"]
    print(f"MH OR over {col} deciles defined on all peaks: {mh(t, f'{col}_dec_all', 'pc'):.3f}")

bw = pyBigWig.open(str(Path("/data2/codex/repos/sdsc/bigwigs/H3K27me3Ctrl.bw")))
ch = bw.chroms()
v0 = np.full(len(g), np.nan); v2 = np.full(len(g), np.nan)
for i, (c, s, e) in enumerate(zip(g.seqnames, g.start, g.end)):
    if c not in ch:
        continue
    s0, e0 = int(s) - 1, min(int(e), ch[c])
    m = bw.stats(c, s0, e0, type="mean", exact=True)[0]
    v0[i] = 0.0 if m is None else m
    m2 = bw.stats(c, max(0, s0 - 2000), min(ch[c], e0 + 2000), type="mean", exact=True)[0]
    v2[i] = 0.0 if m2 is None else m2
bw.close()
rows = []
for lab, v in (("peak interval", v0), ("peak +-2kb", v2)):
    ok = ~np.isnan(v)
    d = pd.qcut(pd.Series(v[ok]).rank(method="first"), 10, labels=False).to_numpy()
    gg = g[ok].assign(dec=d)
    for k, s in gg.groupby("dec"):
        rows.append({"window": lab, "decile": int(k) + 1, "n": len(s),
                     "pct_down": 100 * (s.cls == "Down").mean(), "pct_up": 100 * (s.cls == "Up").mean(),
                     "n_down": int((s.cls == "Down").sum())})
    top = gg.dec == 9
    a = ((gg.cls == "Down") & top).sum(); b = ((gg.cls == "Down") & ~top).sum()
    c = ((gg.cls == "NS") & top).sum(); dd = ((gg.cls == "NS") & ~top).sum()
    print(f"{lab}: top-decile Down {a}/{a+b}, NS {c}/{c+dd}, OR {(a*dd)/(b*c):.3f}; missing {int((~ok).sum())}")
k = pd.DataFrame(rows)
k.to_csv(RES / "k27me3_decile_down_rate_reimplemented.tsv", sep="\t", index=False, float_format="%.4g")
print(k.to_string())
