# research/reviews/opus_audit/code_delegates_1/code/c1_specific_aggregate.py
"""Audit check C1: recompute the all-domain aggregate excess per date (global and local references)
from specific/results/peaks_me3.tsv.gz, to trace README items 1 and 4 (+0.030,-0.024,+0.027,-0.006 global;
+0.08 to +0.16 local250). Read-only on the original tables."""
import sys
from pathlib import Path
import numpy as np, pandas as pd
sys.path.insert(0, "/data2/codex/research/investigations/ub_composition/specific/code")
import specific as S  # noqa
from types import SimpleNamespace
RES = Path("/data2/codex/research/investigations/ub_composition/specific/results")
sh = pd.read_csv(RES / "date_shifts.tsv", sep="\t")
G = SimpleNamespace(Nm=sh.N_mut.to_numpy(float), Nc=sh.N_ctrl.to_numpy(float))
pk = pd.read_csv(RES / "peaks_me3.tsv.gz", sep="\t", low_memory=False)
for ref in S.REFS:
    for sub, m in [("all", np.ones(len(pk), bool)), ("no_active", ~pk.active_overlap.to_numpy())]:
        keep = m & (pk["T"] >= 10).to_numpy() & ~pk.cre.to_numpy() & ~np.isnan(S.offs(pk, ref)).any(1)
        P = pk[keep]
        M, C = S.mc(P); O = S.offs(P, ref)
        vals = [S.set_excess(G, M, C, O, np.ones(len(P)), d) for d in range(4)]
        # also unweighted-by-count: median per-domain excess
        E = np.log2((M / G.Nm + 1 / ((G.Nm + G.Nc) / 2)) / (C / G.Nc + 1 / ((G.Nm + G.Nc) / 2))) - O
        print(ref, sub, "n", len(P), "set excess by date", np.round(vals, 3), "median per-domain", np.round(np.median(E, 0), 3))
