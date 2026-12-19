# research/reviews/opus_audit/rederive_me3_compartment/verify/f3_pairing.py
"""F3 follow-up: how much do per-pair adult H3K27me3 values for 2025-04-01 depend on the within-date pairing?
Cells (verifier bin-level counts): active∩ub-up, active∩no call, me3_only (all overlays). Share = cell / readable.
Usage: python f3_pairing.py COUNTDIR OUTDIR
"""
import sys
from datetime import datetime, timezone
from pathlib import Path
import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
print("start", datetime.now(timezone.utc).isoformat())
L = pd.read_csv(HERE / "libraries.tsv", sep="\t", dtype=str)
L = L[L.assay == "me3_adult"]
sh = {}
for r in L.itertuples():
    k = np.load(Path(sys.argv[1]) / f"{r.id}.npz")["ka"].reshape(5, 4)
    t = k[:4].sum()
    sh[r.name] = dict(active_up=k[2, 1] / t, active_none=k[2, 0] / t, me3_only=k[1].sum() / t)
rows = []
for lab, pairs in [("numbered", [(3, 3), (4, 4)]), ("swapped", [(3, 4), (4, 3)])]:
    for c, m in pairs:
        C, M = sh[f"H3K27me3LateCtrl{c}"], sh[f"H3K27me3LateMut{m}"]
        rows.append(dict(pairing=lab, pair=f"Ctrl{c}/Mut{m}", **{k: np.log2(M[k] / C[k]) for k in C}))
for k in ["active_up", "active_none", "me3_only"]:
    pass
date = {k: np.mean([np.log2(sh[f"H3K27me3LateMut{i}"][k]) for i in (3, 4)]) - np.mean([np.log2(sh[f"H3K27me3LateCtrl{i}"][k]) for i in (3, 4)])
        for k in ["active_up", "active_none", "me3_only"]}
rows.append(dict(pairing="date_2v2", pair="Ctrl3+4/Mut3+4", **date))
R = pd.DataFrame(rows)
R.to_csv(Path(sys.argv[2]) / "f3_pairing.tsv", sep="\t", index=False, float_format="%.4f")
print(R.round(4).to_string(index=False))
print("end", datetime.now(timezone.utc).isoformat())
