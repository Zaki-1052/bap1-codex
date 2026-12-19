# research/reviews/opus_audit/ring1b_propagation/verify/code/opus_cross_pairs.py
"""Verifier check of RP2: recompute Opus's signal-fraction-scaled RING1B class contrasts for every
mutant-control pairing within prep 260810 (labelled and cross pairs), and every ctrl-ctrl pairing,
from Opus's per-library share tables. adj_c = log2(R_c / R_quiet), R_c = (s_c,B - t_c)/(s_c,A - t_c).
Also reports the correlation, across the four labelled pairs, between R_quiet and each class contrast."""
from itertools import permutations
from pathlib import Path
import numpy as np, pandas as pd
OA = Path("/data2/codex/research/investigations/ub_composition/other_assays/results")
V = Path(__file__).resolve().parents[1]
s = pd.read_csv(OA / "library_shares.tsv", sep="\t", dtype={"date": str})
s = s[(s.assay == "RING1B_adult") & (s.dedup == "unique") & (s.route == "pairs")].set_index("sample")
t = pd.read_csv(OA / "territory_shares.tsv", sep="\t", header=None, index_col=0)[1].to_dict()
h = pd.read_csv(OA / "hox_library_shares.tsv", sep="\t"); h = h[h.assay == "RING1B_adult"].set_index("sample")
s["s_hox"] = h.loc[s.index, "s_hox"]; t["hox"] = float((h.s_hox / h.e_hox).median())
K = ["quiet", "hox", "ov_up", "ov_down", "me3_only"]
def con(a, b):
    r = {f"raw_{k}": np.log2(s.loc[b, f"s_{k}"] / s.loc[a, f"s_{k}"]) for k in K}
    R = {k: (s.loc[b, f"s_{k}"] - t[k]) / (s.loc[a, f"s_{k}"] - t[k]) for k in K}
    r["R_quiet"] = R["quiet"]
    r.update({f"adj_{k}": np.log2(R[k] / R["quiet"]) for k in K if k != "quiet"})
    return r
rows = []
C810 = ["Ring1Bctrl1", "Ring1Bctrl2", "Ring1Bctrl3"]; M810 = ["Ring1Bmut1", "Ring1Bmut2", "Ring1Bmut3"]
for c in C810:
    for m in M810:
        lab = "labelled" if c[-1] == m[-1] else "cross"
        rows.append({"kind": lab, "A": c, "B": m, **con(c, m)})
for a, b in permutations(C810, 2):
    if a < b:
        rows.append({"kind": "ctrl-ctrl", "A": a, "B": b, **con(a, b)})
rows.append({"kind": "labelled_p4", "A": "Ring1Bctrl4", "B": "Ring1Bmut4", **con("Ring1Bctrl4", "Ring1Bmut4")})
D = pd.DataFrame(rows)
D.to_csv(V / "results/opus_cross_pairs.tsv", sep="\t", index=False, float_format="%.4f")
pd.set_option("display.width", 250)
print(D.round(3).to_string(index=False))
print("\nMean over all 9 mutant-control pairings in 260810 (labelled + cross), by mutant:")
print(D[D.kind.isin(["labelled", "cross"])].groupby("B")[["R_quiet", "raw_hox", "adj_hox", "adj_ov_up", "adj_ov_down", "raw_me3_only"]].mean().round(3).to_string())
print("\n260810 labelled mean (p1-p3):"); print(D[D.kind == "labelled"][["raw_hox", "adj_hox", "adj_ov_up", "adj_ov_down", "raw_me3_only", "adj_me3_only"]].mean().round(3).to_string())
lab4 = D[D.kind.isin(["labelled", "labelled_p4"])]
print("\nCorrelation with R_quiet across the 4 labelled pairs:")
for c in ["raw_hox", "adj_hox", "raw_me3_only", "adj_ov_up", "adj_ov_down"]:
    print(c, round(np.corrcoef(lab4.R_quiet, lab4[c])[0, 1], 3))
