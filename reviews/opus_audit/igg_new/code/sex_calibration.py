# research/reviews/opus_audit/igg_new/code/sex_calibration.py
"""Calibrate the chrX and chrY:0.5-3 Mb density ratios (sex_check.py) on the 12 plotted adult H2AK119ub tracks,
whose sexes are in the public metadata (plotted Ctrl{i}/Mut{i} assumed = public H2AK119ubLateCtrl{i}/Mut{i}).
Also report how the chrY:0.5-3 Mb signal is spread (fraction in the top 10 of 250 10-kb windows)."""
import sys, datetime
from pathlib import Path
import numpy as np, pandas as pd, pyBigWig
sys.path.insert(0, str(Path(__file__).resolve().parent))
from bwsum import IGG, UB_TRACKS, CHROMS, cumulative, window_sum
META = "/data2/codex/research/investigations/fragments/results/public_metadata.tsv"
meta = pd.read_csv(META, sep="\t", dtype=str).set_index("public_name")
AUTO_BP, X_BP, Y_BP = 1348436804, 67009884, 820182     # from logs/sex_check.log
print("UTC", datetime.datetime.now(datetime.timezone.utc).isoformat())
rows = []
for name, p in {**IGG, **UB_TRACKS}.items():
    bw = pyBigWig.open(p)
    auto = sum(window_sum(*cumulative(bw, c), 0, bw.chroms()[c]) for c in CHROMS)
    xs = window_sum(*cumulative(bw, "chrX"), 0, bw.chroms()["chrX"])
    x, y = cumulative(bw, "chrY")
    w = np.diff(np.interp(np.arange(500_000, 3_000_001, 10_000, dtype=float), x, y))
    d = auto / AUTO_BP
    pub = name.replace("H2AK119ubCtrl", "H2AK119ubLateCtrl").replace("H2AK119ubMut", "H2AK119ubLateMut")
    rows.append(dict(track=name, sex=meta.loc[pub, "sex"] if pub in meta.index else "unknown",
                     x_ratio=xs / X_BP / d, y_ratio=w.sum() / Y_BP / d, y_top10_share=np.sort(w)[-10:].sum() / w.sum(),
                     y_windows_nonzero=int((w > 0).sum())))
R = pd.DataFrame(rows)
print(R.round(3).to_string(index=False))
R.to_csv(Path(__file__).resolve().parents[1] / "results" / "sex_calibration.tsv", sep="\t", index=False)
