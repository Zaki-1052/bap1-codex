# research/reviews/opus_audit/ring1b_propagation/verify/code/kr_depth.py
"""Verifier check of RP5: how many RING1B fragments per library underlie the per-pair window ratios whose
between-pair correlation is 0.04-0.11? Reads the auditor's window counts and Astra's window table."""
import numpy as np, pandas as pd
c = pd.read_parquet("/data2/codex/research/reviews/opus_audit/ring1b_propagation/results/kr_window_ring_counts.parquet")
w = pd.read_parquet("/data2/codex/research/investigations/acquisition/results/windows.parquet", columns=["flag_ring", "ring_pool"])
libs = [x for x in c.columns if x.startswith("Ring1B")]
six = libs[:6]
for name, sel in [("pool6>=10", w.ring_pool >= 10), ("flag_ring", w.flag_ring)]:
    x = c.loc[sel, libs]
    print(name, "windows", int(sel.sum()), "median fragments per library:", x.median().to_dict())
    print("  median pooled six:", float(x[six].sum(axis=1).median()), " frac windows with a zero in any of the six:", float((x[six] == 0).any(axis=1).mean()))
